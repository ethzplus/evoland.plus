/*
Allocation-ready transition potentials of one posterior period: the raw potentials scaled per
transition to the rate of the transition, then closed per coordinate point so that its values
sum to at most 1. Potentials and rates are each read through the lineage of their own run.

Interpolated by `ducklake_db$get_query()`, requiring
Filters:
- {id_period_post}
- {id_run_trans_pot}: the run whose raw potentials are read
- {id_run}: the run whose rates the potentials are scaled to
Data sources:
- {runs_read_expr}
- {trans_pot_read_expr}, {trans_demand_read_expr}: every run's own rows, as stored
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
      id_run in ({id_run_trans_pot}, {id_run})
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
  -- per transition, the nearest run of the lineage of id_run_trans_pot that holds potentials
  nearest_trans_pot as (
    select
      s.id_trans,
      s.id_period_post,
      arg_min(s.id_run, l.inheritance_distance) as id_run
    from
      lineage l
      inner join (
        select distinct
          id_run,
          id_trans,
          id_period_post
        from
          {trans_pot_read_expr}
          -- keeps the scan from reading every run's files
          semi join lineage using (id_run)
        where
          id_period_post = {id_period_post}
      ) s using (id_run)
    where
      l.id_run_origin = {id_run_trans_pot}
    group by
      s.id_trans,
      s.id_period_post
  ),
  -- per transition, the nearest run of the lineage of id_run that holds a rate
  nearest_trans_demand as (
    select
      s.id_period,
      s.id_trans,
      arg_min(s.id_run, l.inheritance_distance) as id_run
    from
      lineage l
      inner join (
        select distinct
          id_run,
          id_period,
          id_trans
        from
          {trans_demand_read_expr}
        where
          id_period = {id_period_post}
      ) s using (id_run)
    where
      l.id_run_origin = {id_run}
    group by
      s.id_period,
      s.id_trans
  ),
  raw as (
    select
      t.id_trans,
      t.id_coord,
      t.id_period_post,
      t.value,
      r.rate,
      avg(t.value) over (
        partition by
          t.id_trans
      ) as mean_value
    from
      {trans_pot_read_expr} t
      semi join nearest_trans_pot using (id_run, id_trans, id_period_post)
      inner join (
        select
          r.id_trans,
          r.rate
        from
          {trans_demand_read_expr} r
          semi join nearest_trans_demand using (id_run, id_period, id_trans)
        where
          r.id_period = {id_period_post}
      ) r using (id_trans)
    where
      t.id_period_post = {id_period_post}
  ),
  scaled as (
    select
      id_trans,
      id_coord,
      id_period_post,
      case
        when mean_value > 0 then value * rate / mean_value
        else 0.0
      end as scaled_value
    from
      raw
  ),
  closed as (
    select
      id_trans,
      id_coord,
      id_period_post,
      case
        when sum(scaled_value) over (
          partition by
            id_coord
        ) > 1.0 then scaled_value / sum(scaled_value) over (
          partition by
            id_coord
        )
        else scaled_value
      end as value
    from
      scaled
  )
select
  id_trans,
  id_coord,
  id_period_post,
  value
from
  closed
