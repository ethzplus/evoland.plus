/*
The rows of a run-scoped table as one run reads them through its lineage: per slice of the
table, the rows of the nearest run of the lineage that holds the slice. A slice is one
combination of the table's inherit_by columns, e.g. id_period for lulc_data_t; the static
period 0 is a slice of its own. The rows keep the id_run of the run that stores them.

A query that reads several run-scoped tables, or one table twice, resolves the lineage once
instead, with the same lineage CTE and a nearest_<table> CTE per table; see pred_wide.sql.

Interpolated by `ducklake_db$interpolate_sql()`, requiring
Filters:
- {id_run}: the reading run
Columns:
- {`inherit_by`*}: the columns that form a slice, from the table's specification
Data sources:
- {runs_read_expr}
- {table_read_expr}: the table as stored, every run's own rows
Output: the columns of the table
*/
(
  with recursive
    -- the reading run and its ancestors, at their distance from it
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
    -- per slice, the nearest run of the lineage that holds it
    nearest as (
      select
        s.* exclude (id_run),
        arg_min(s.id_run, l.inheritance_distance) as id_run
      from
        lineage l
        inner join (
          select distinct
            id_run,
            {`inherit_by`*}
          from
            {table_read_expr}
            -- keeps the scan from reading every run's files
            semi join lineage using (id_run)
        ) s using (id_run)
      group by all
    )
  select
    t.*
  from
    {table_read_expr} t
    -- an inner join, as nearest holds a slice once: through a semi join, a filter outside this
    -- subquery leaves DuckDB scanning files of runs outside the lineage
    inner join nearest using (id_run, {`inherit_by`*})
)
