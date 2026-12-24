/*
The transition rates each run demands, next to the ones realized in its land use, per period
and transition. Each run reads trans_demand_t, trans_viability_t and lulc_data_t through its
lineage: per period and transition, per transition and per period, respectively, the rows of the
nearest run that holds them. trans_rates_v() computes the demanded cells from id_lulc_anterior,
is_viable and n_anterior, the cells of the anterior class at the start of the period.

Interpolated by `ducklake_db$get_query()`, requiring
Filters:
- {all_runs}: true to read every run, else the runs {id_run*}
*/
with
  -- per requested run and period, the nearest run of its lineage that holds land use for it
  nearest_lulc as (
    select
      id_run_origin,
      id_period,
      id_run
    from
      dl_db.lulc_data_nearest_v
    where
      {all_runs}
      or id_run_origin in ({id_run*})
  ),
  -- counted once per stored period, however many runs inherit it
  stored_counts as (
    select
      t.id_run,
      t.id_period,
      t.id_lulc,
      count(*)::integer as n_cells
    from
      dl_db.lulc_data_t t
      semi join nearest_lulc using (id_run, id_period)
    group by
      t.id_run,
      t.id_period,
      t.id_lulc
  ),
  demanded as (
    select
      t.id_run_origin as id_run,
      t.id_period,
      t.id_trans,
      m.id_lulc_anterior,
      coalesce(v.is_viable, true) as is_viable,
      -- null without land use at the start of the period
      case
        when l.id_run is not null then coalesce(c.n_cells, 0)
      end as n_anterior,
      t.rate
    from
      dl_db.trans_demand_resolved_v t
      inner join dl_db.trans_meta_t m using (id_trans)
      left join dl_db.trans_viability_resolved_v v on v.id_run_origin = t.id_run_origin
      and v.id_trans = t.id_trans
      left join nearest_lulc l on l.id_run_origin = t.id_run_origin
      and l.id_period = t.id_period - 1
      left join stored_counts c on c.id_run = l.id_run
      and c.id_period = l.id_period
      and c.id_lulc = m.id_lulc_anterior
    where
      {all_runs}
      or t.id_run_origin in ({id_run*})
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
      inner join dl_db.lulc_data_t ant on ant.id_run = c.id_run_anterior
      and ant.id_period = c.id_period - 1
      -- left join: a class whose cells all lack land use in id_period still realizes a rate of 0
      left join dl_db.lulc_data_t post on post.id_run = c.id_run_post
      and post.id_period = c.id_period
      and post.id_coord = ant.id_coord
    group by
      c.id_period,
      c.id_run_anterior,
      c.id_run_post,
      ant.id_lulc,
      post.id_lulc
  ),
  -- every transition whose anterior class has cells, at 0 if it did not happen
  realized as (
    select
      c.id_run_origin as id_run,
      c.id_period,
      m.id_trans,
      coalesce(f.n_cells, 0)::integer as count,
      coalesce(f.n_cells / a.n_cells, 0) as rate
    from
      consecutive_lulc c
      inner join stored_counts a on a.id_run = c.id_run_anterior
      and a.id_period = c.id_period - 1
      inner join dl_db.trans_meta_t m on m.id_lulc_anterior = a.id_lulc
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
  d.id_lulc_anterior,
  d.is_viable,
  d.n_anterior,
  d.rate as rate_demanded,
  r.count as count_realized,
  r.rate as rate_realized
from
  demanded d
  full join realized r using (id_run, id_period, id_trans)
where
  -- a transition that neither has a demand, which may be 0, nor happened is left out
  d.id_trans is not null
  or r.count > 0
order by
  id_run,
  id_period,
  id_trans
