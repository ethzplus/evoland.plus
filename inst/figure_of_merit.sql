/*
Pontius' figure of merit of simulated against observed land use change, per simulated run and,
optionally, per transition. Cells without land use in any of the three LULC datasets are ignored.
Each run reads lulc_data_t through its lineage: per period, the rows of the nearest run that
holds it.

Interpolated by `ducklake_db$get_query()`, requiring
Filters:
- {id_period_anterior}
- {id_period_post}
- {id_run_reference}: the run holding the initial and observed land use
- {id_run_simulated*}: the simulated runs
- {exclude_id_lulc*}: classes whose cells, as initial or observed class, are left out
Data sources:
- {runs_read_expr}
- {lulc_data_read_expr}: every run's own rows, as stored
Output:
- {`result`}: "overall" or "per_transition"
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
      id_run in ({id_run_reference}, {id_run_simulated*})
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
        where
          id_period in ({id_period_anterior}, {id_period_post})
      ) s using (id_run)
    group by
      l.id_run_origin,
      s.id_period
  ),
  reference as (
    select
      t.id_coord,
      t.id_period,
      t.id_lulc
    from
      {lulc_data_read_expr} t
      inner join nearest_lulc n using (id_run, id_period)
    where
      n.id_run_origin = {id_run_reference}
      -- restated, so that the scan reads these periods only
      and t.id_period in ({id_period_anterior}, {id_period_post})
  ),
  simulated as (
    select
      n.id_run_origin as id_run,
      t.id_coord,
      t.id_lulc
    from
      {lulc_data_read_expr} t
      inner join nearest_lulc n using (id_run, id_period)
    where
      n.id_run_origin in ({id_run_simulated*})
      and t.id_period = {id_period_post}
  ),
  cells as (
    select
      s.id_run,
      a.id_lulc as initial,
      o.id_lulc as observed,
      s.id_lulc as simulated
    from
      reference a
      inner join reference o on o.id_coord = a.id_coord
      and o.id_period = {id_period_post}
      inner join simulated s on s.id_coord = a.id_coord
    where
      a.id_period = {id_period_anterior}
      -- an empty exclusion arrives as [NULL], which contains no class
      and not list_contains([{exclude_id_lulc*}]::integer[], a.id_lulc)
      and not list_contains([{exclude_id_lulc*}]::integer[], o.id_lulc)
  ),
  n_initial as (
    select
      id_run,
      initial,
      count(*) as n_initial
    from
      cells
    group by
      id_run,
      initial
  ),
  observed_flows as (
    select
      id_run,
      initial,
      observed as posterior,
      count(*) as observed,
      count(*) filter (
        where
          simulated = observed
      ) as hits
    from
      cells
    where
      observed != initial
    group by
      id_run,
      initial,
      observed
  ),
  simulated_flows as (
    select
      id_run,
      initial,
      simulated as posterior,
      count(*) as simulated
    from
      cells
    where
      simulated != initial
    group by
      id_run,
      initial,
      simulated
  ),
  -- hits_null: hits expected when each transition's simulated quantity is placed at random
  -- among the cells of its initial class
  flows as (
    select
      id_run,
      initial,
      posterior,
      coalesce(o.observed, 0) as observed,
      coalesce(s.simulated, 0) as simulated,
      coalesce(o.hits, 0) as hits,
      n.n_initial,
      coalesce(o.observed, 0) * coalesce(s.simulated, 0) / n.n_initial as hits_null
    from
      observed_flows o
      full join simulated_flows s using (id_run, initial, posterior)
      inner join n_initial n using (id_run, initial)
  ),
  per_transition as (
    select
      id_run,
      initial as id_lulc_anterior,
      posterior as id_lulc_posterior,
      observed::integer as observed,
      simulated::integer as simulated,
      hits::integer as hits,
      hits / (observed + simulated - hits) as figure_of_merit,
      hits_null / (observed + simulated - hits_null) as figure_of_merit_null
    from
      flows
    order by
      id_run,
      initial,
      posterior
  ),
  -- union of observed and simulated change expected under random allocation, per initial class
  null_per_initial as (
    select
      id_run,
      sum(hits_null) as hits_null,
      sum(observed) + sum(simulated) - sum(observed) * sum(simulated) / any_value(n_initial)
        as union_null
    from
      flows
    group by
      id_run,
      initial
  ),
  components as (
    select
      id_run,
      count(*) filter (
        where
          observed != initial
          and simulated = observed
      ) as hits,
      count(*) filter (
        where
          observed != initial
          and simulated != initial
          and simulated != observed
      ) as wrong_hits,
      count(*) filter (
        where
          observed != initial
          and simulated = initial
      ) as misses,
      count(*) filter (
        where
          observed = initial
          and simulated != initial
      ) as false_alarms
    from
      cells
    group by
      id_run
  ),
  overall as (
    select
      c.id_run,
      c.hits::integer as hits,
      c.wrong_hits::integer as wrong_hits,
      c.misses::integer as misses,
      c.false_alarms::integer as false_alarms,
      c.hits / nullif(c.hits + c.wrong_hits + c.misses + c.false_alarms, 0) as figure_of_merit,
      c.hits / nullif(c.hits + c.wrong_hits + c.misses, 0) as producers_accuracy,
      c.hits / nullif(c.hits + c.wrong_hits + c.false_alarms, 0) as users_accuracy,
      n.hits_null / n.union_null as figure_of_merit_null
    from
      components c
      left join (
        select
          id_run,
          sum(hits_null) as hits_null,
          sum(union_null) as union_null
        from
          null_per_initial
        group by
          id_run
      ) n using (id_run)
    order by
      c.id_run
  )
select
  *
from
  {`result`}
