/*
The land use transitions of one run as a subquery: per coordinate point and period, its class
in the previous period and in the period itself, with every period read through the lineage of
the run.

Interpolated by `ducklake_db$interpolate_sql()`, requiring
Filters:
- {id_run}: the run whose lineage is read
Data sources:
- {runs_read_expr}
- {lulc_data_read_expr}: every run's own rows, as stored
*/
(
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
        id_run in ({id_run})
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
        ) s using (id_run)
      group by
        s.id_period
    ),
    lulc as (
      select
        t.*
      from
        {lulc_data_read_expr} t
        -- an inner join, as nearest_lulc holds a period once: a semi join can leave DuckDB
        -- scanning files of runs outside the lineage
        inner join nearest_lulc using (id_run, id_period)
    )
  select
    curr.id_period,
    prev.id_lulc as id_lulc_anterior,
    curr.id_lulc as id_lulc_posterior,
    curr.id_coord
  from
    lulc curr
    inner join lulc prev on curr.id_coord = prev.id_coord
    and curr.id_period = prev.id_period + 1
)
