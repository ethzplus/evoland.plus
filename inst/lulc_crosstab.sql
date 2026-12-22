/*
Cross-tabulation of the land use of two periods: per pair of classes, the number of cells in
the first class in id_period_anterior and in the second in id_period_post. Each period is read
through the lineage of its own run. Cells missing from either period are ignored.

Interpolated by `ducklake_db$get_query()`, requiring
Filters:
- {id_period_anterior}, {id_run_anterior}: the anterior period and the run it is read from
- {id_period_post}, {id_run_post}: the posterior period and the run it is read from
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
      id_run in ({id_run_anterior}, {id_run_post})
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
  anterior as (
    select
      t.id_coord,
      t.id_lulc
    from
      {lulc_data_read_expr} t
      semi join (
        select
          id_run,
          id_period
        from
          nearest_lulc
        where
          id_run_origin = {id_run_anterior}
          and id_period = {id_period_anterior}
      ) using (id_run, id_period)
    where
      -- restated, so that the scan reads this period only
      t.id_period = {id_period_anterior}
  ),
  post as (
    select
      t.id_coord,
      t.id_lulc
    from
      {lulc_data_read_expr} t
      semi join (
        select
          id_run,
          id_period
        from
          nearest_lulc
        where
          id_run_origin = {id_run_post}
          and id_period = {id_period_post}
      ) using (id_run, id_period)
    where
      t.id_period = {id_period_post}
  )
select
  a.id_lulc as id_lulc_anterior,
  p.id_lulc as id_lulc_posterior,
  count(*)::integer as n_cells
from
  anterior a
  inner join post p using (id_coord)
group by
  a.id_lulc,
  p.id_lulc
order by
  a.id_lulc,
  p.id_lulc
