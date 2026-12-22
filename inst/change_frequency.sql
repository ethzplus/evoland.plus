/*
Change frequency of ensembles of simulated land use: per ensemble, posterior period and cell, the
share of the member runs that put the cell in a class other than its anterior class in the
reference run, or, given id_lulc_posterior, in that class. A cell that no member holds has no row.

The reference run reads its anterior land use through its lineage. Members are read from their own
rows of lulc_data_t, not through their lineage, as in brier_score.sql; n_members counts the
members that hold the cell.

Interpolated by `ducklake_db$get_query()`, requiring
Filters:
- {id_run_reference}: the run holding the anterior land use
- {id_period_anterior}
- {id_period_post*}
- {id_lulc_posterior}: the class to count, or NULL to count every class but the anterior one
Ensembles, one element per member run:
- {ensemble*}: name of the ensemble
- {ensemble_position*}: position of the ensemble in the order given, for the output
- {id_run*}: the member run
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
      id_run in ({id_run_reference})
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
  -- per period, the nearest run of the lineage that holds land use for it
  nearest_lulc as (
    select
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
          id_period = {id_period_anterior}
      ) s using (id_run)
    group by
      s.id_period
  ),
  -- the anterior land use of the reference run
  anterior as (
    select
      t.id_coord,
      t.id_lulc
    from
      {lulc_data_read_expr} t
      semi join nearest_lulc using (id_run, id_period)
    where
      -- restated, so that the scan reads this period only
      t.id_period = {id_period_anterior}
  ),
  members as (
    select
      unnest([{ensemble*}]) as ensemble,
      unnest([{ensemble_position*}]::integer[]) as ensemble_position,
      unnest([{id_run*}]::integer[]) as id_run
  ),
  counts as (
    select
      m.ensemble,
      any_value(m.ensemble_position) as ensemble_position,
      s.id_period as id_period_post,
      s.id_coord,
      count(*) as n_members,
      count(*) filter (
        where
          coalesce(s.id_lulc = {id_lulc_posterior}::integer, s.id_lulc != a.id_lulc)
      ) as n_counted
    from
      members m
      inner join {lulc_data_read_expr} s on s.id_run = m.id_run
      and s.id_period in ({id_period_post*})
      inner join anterior a using (id_coord)
    group by
      m.ensemble,
      s.id_period,
      s.id_coord
  )
select
  ensemble,
  id_period_post,
  id_coord,
  n_members::integer as n_members,
  n_counted / n_members as share
from
  counts
order by
  ensemble_position,
  id_period_post,
  id_coord
