/*
The rows of a run-scoped table as runs read them through their lineages: per reading run and
slice of the table, the rows of the nearest run in the lineage that holds the slice. A slice is
one combination of the table's inherit_by columns, e.g. id_period for lulc_data_t; the static
period 0 is a slice of its own.

Interpolated by `ducklake_db$interpolate_sql()`, requiring
Lineage, one element per reading run and run of its lineage, resolved by `get_lineage()`:
- {id_run_reading*}: the reading run
- {id_run_ancestor*}: the run itself or one of its ancestors
- {depth*}: 1 for the run itself, 2 for its parent, and so on
Columns:
- {`inherit_by`*}: the columns that form a slice, from the table's specification
- {`label`}: the run each row is labelled with as id_run; id_run_reading for the reading run,
  id_run for the run that stores it
Data sources:
- {base_read_expr}: the table as stored, every run's own rows
Output: the columns of the table
*/
(
  with
    lineage as (
      select
        unnest([{id_run_reading*}]::integer[]) as id_run,
        unnest([{id_run_ancestor*}]::integer[]) as id_run_ancestor,
        unnest([{depth*}]::integer[]) as depth
    ),
    slices as (
      select distinct
        id_run,
        {`inherit_by`*}
      from
        {base_read_expr}
      where
        id_run in (select id_run_ancestor from lineage)
    ),
    -- per reading run and slice, the nearest run of its lineage that holds the slice
    nearest as (
      select
        l.id_run as id_run_reading,
        s.* exclude (id_run),
        arg_min(s.id_run, l.depth) as id_run
      from
        lineage l
        inner join slices s on s.id_run = l.id_run_ancestor
      group by all
    )
  select
    c.* replace (n.{`label`} as id_run)
  from
    {base_read_expr} c
    inner join nearest n using (id_run, {`inherit_by`*})
)
