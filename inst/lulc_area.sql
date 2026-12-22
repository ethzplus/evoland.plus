/*
The number of cells and the share of each land use class, per run and period. Each run reads
lulc_data_t through its lineage: per period, the rows of the nearest run that holds it.

Interpolated by `ducklake_db$get_query()`, requiring
Filters:
- {all_runs}: true to read every run, else the runs {id_run*}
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
  -- counted once per stored period, however many runs inherit it
  stored_counts as (
    select
      t.id_run,
      t.id_period,
      t.id_lulc,
      count(*)::integer as n_cells
    from
      {lulc_data_read_expr} t
      semi join nearest_lulc using (id_run, id_period)
    group by
      t.id_run,
      t.id_period,
      t.id_lulc
  )
select
  n.id_run_origin as id_run,
  c.id_period,
  c.id_lulc,
  c.n_cells,
  c.n_cells / sum(c.n_cells) over (partition by n.id_run_origin, c.id_period) as share
from
  nearest_lulc n
  inner join stored_counts c using (id_run, id_period)
order by
  n.id_run_origin,
  c.id_period,
  c.id_lulc
