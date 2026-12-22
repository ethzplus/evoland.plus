/*
Quantity and allocation disagreement (Pontius & Millones 2011) and Kappa Simulation with its
components KTransition and KTransloc (van Vliet et al. 2011) of simulated against observed land
use, per simulated run. Cells missing from any of the three land uses are ignored. Each run
reads lulc_data_t through its lineage: per period, the rows of the nearest run that holds it.

The disagreements compare the observed and simulated classes over all cells. Kappa Simulation
compares them with the agreement expected when, within each initial class, the observed and
the simulated transitions are placed independently at random among its cells. Computed on cell
counts, its denominators are exactly 0 where they should be, and the ratio is then null.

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
      ) as agreeing
    from
      cells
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
    group by
      id_run,
      initial,
      simulated
  ),
  -- the transition matrices, persistence included, of the observed and the simulated change
  flows as (
    select
      id_run,
      initial,
      posterior,
      coalesce(o.observed, 0) as observed,
      coalesce(s.simulated, 0) as simulated,
      coalesce(o.agreeing, 0) as agreeing,
      n.n_initial
    from
      observed_flows o
      full join simulated_flows s using (id_run, initial, posterior)
      inner join n_initial n using (id_run, initial)
  ),
  -- per class at id_period_post, whatever the initial class
  classes as (
    select
      id_run,
      posterior,
      sum(observed) as observed,
      sum(simulated) as simulated,
      sum(agreeing) as agreeing
    from
      flows
    group by
      id_run,
      posterior
  ),
  disagreement as (
    select
      id_run,
      sum(observed) as n_cells,
      sum(agreeing) as agreeing,
      sum(abs(observed - simulated)) / 2 / sum(observed) as quantity_disagreement,
      sum(least(observed, simulated) - agreeing) / sum(observed) as allocation_disagreement
    from
      classes
    group by
      id_run
  ),
  -- agreeing cells expected from random placement of the transitions within each initial class,
  -- and the most that the simulated quantities of the transitions allow
  kappa as (
    select
      id_run,
      sum(observed * simulated / n_initial) as expected,
      sum(least(observed, simulated)) as maximum
    from
      flows
    group by
      id_run
  )
select
  d.id_run,
  d.quantity_disagreement,
  d.allocation_disagreement,
  (d.agreeing - k.expected) / nullif(d.n_cells - k.expected, 0) as ksim,
  (k.maximum - k.expected) / nullif(d.n_cells - k.expected, 0) as ktransition,
  (d.agreeing - k.expected) / nullif(k.maximum - k.expected, 0) as ktransloc
from
  disagreement d
  inner join kappa k using (id_run)
order by
  d.id_run
