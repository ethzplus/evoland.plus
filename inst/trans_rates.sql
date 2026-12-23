/*
The transition rates each run demands, next to the ones realized in its land use, per period
and transition. Each run reads trans_demand_t and lulc_data_t through its lineage: per period
and transition, respectively per period, the rows of the nearest run that holds them.

Interpolated by `ducklake_db$get_query()`, requiring
Filters:
- {all_runs}: true to read every run, else the runs {id_run*}
Data sources:
- {runs_read_expr}
- {trans_demand_read_expr}, {lulc_data_read_expr}: every run's own rows, as stored
- {trans_meta_read_expr}
*/
with recursive
  -- each requested run as id_run_origin, with itself and its ancestors as id_run
  lineage as (
    select
      id_run as id_run_origin,
      id_run,
      parent_id_run,
      0 as inheritance_distance
    from
      {runs_read_expr}
    where
      {all_runs}
      or id_run in ({id_run*})
    union all
    select
      l.id_run_origin,
      r.id_run,
      r.parent_id_run,
      l.inheritance_distance + 1 as inheritance_distance
    from
      {runs_read_expr} r
      inner join lineage l on r.id_run = l.parent_id_run
  ),
  -- per requested run, period and transition, the nearest run of its lineage that holds a rate
  nearest_trans_demand as (
    select
      l.id_run_origin,
      s.id_period,
      s.id_trans,
      arg_min(s.id_run, l.inheritance_distance) as id_run
    from
      lineage l
      inner join {trans_demand_read_expr} s using (id_run)
    group by
      l.id_run_origin,
      s.id_period,
      s.id_trans
  ),
  demanded as (
    select
      n.id_run_origin as id_run,
      t.id_period,
      t.id_trans,
      t.count,
      t.rate
    from
      {trans_demand_read_expr} t
      inner join nearest_trans_demand n using (id_run, id_period, id_trans)
  ),
  -- per requested run and period, the nearest run of its lineage that holds land use for it
  nearest_lulc as (
    select
      l.id_run_origin,
      s.id_period,
      arg_min(s.id_run, l.inheritance_distance) as id_run
    from
      lineage l
      inner join (
        select distinct
          id_run,
          id_period
        from
          {lulc_data_read_expr}
          -- keeps the scan from reading every run's files
          semi join lineage using (id_run)
      ) s using (id_run)
    group by
      l.id_run_origin,
      s.id_period
  ),
  -- the runs that store the land use of each period and of the period before
  consecutive_lulc as (
    select
      post.id_run_origin,
      post.id_period,
      ant.id_run as id_run_anterior,
      post.id_run as id_run_post
    from
      nearest_lulc post
      inner join nearest_lulc ant on ant.id_run_origin = post.id_run_origin
      and ant.id_period = post.id_period - 1
  ),
  -- counted once per stored pair of periods, however many runs inherit it
  stored_flows as (
    select
      c.id_period,
      c.id_run_anterior,
      c.id_run_post,
      ant.id_lulc as id_lulc_anterior,
      post.id_lulc as id_lulc_posterior,
      count(post.id_coord) as n_cells
    from
      (
        select distinct
          id_period,
          id_run_anterior,
          id_run_post
        from
          consecutive_lulc
      ) c
      inner join {lulc_data_read_expr} ant on ant.id_run = c.id_run_anterior
      and ant.id_period = c.id_period - 1
      -- left join: a class whose cells all lack land use in id_period still realizes a rate of 0
      left join {lulc_data_read_expr} post on post.id_run = c.id_run_post
      and post.id_period = c.id_period
      and post.id_coord = ant.id_coord
    group by
      c.id_period,
      c.id_run_anterior,
      c.id_run_post,
      ant.id_lulc,
      post.id_lulc
  ),
  stored_anterior as (
    select
      id_period,
      id_run_anterior,
      id_run_post,
      id_lulc_anterior,
      sum(n_cells) as n_anterior
    from
      stored_flows
    group by
      id_period,
      id_run_anterior,
      id_run_post,
      id_lulc_anterior
  ),
  -- every transition whose anterior class has cells, at 0 if it did not happen
  realized as (
    select
      c.id_run_origin as id_run,
      c.id_period,
      m.id_trans,
      coalesce(f.n_cells, 0)::integer as count,
      coalesce(f.n_cells / nullif(a.n_anterior, 0), 0) as rate
    from
      consecutive_lulc c
      inner join stored_anterior a using (id_period, id_run_anterior, id_run_post)
      inner join {trans_meta_read_expr} m using (id_lulc_anterior)
      left join stored_flows f on f.id_period = c.id_period
      and f.id_run_anterior = c.id_run_anterior
      and f.id_run_post = c.id_run_post
      and f.id_lulc_anterior = m.id_lulc_anterior
      and f.id_lulc_posterior = m.id_lulc_posterior
  )
select
  id_run,
  id_period,
  id_trans,
  d.count as count_demanded,
  d.rate as rate_demanded,
  r.count as count_realized,
  r.rate as rate_realized
from
  demanded d
  full join realized r using (id_run, id_period, id_trans)
where
  -- a transition that was neither demanded nor happened is left out
  d.id_trans is not null
  or r.count > 0
order by
  id_run,
  id_period,
  id_trans
