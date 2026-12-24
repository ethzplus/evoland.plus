/*
Per run (id_run_origin) and slice of a run-scoped table, the nearest run of its lineage that
holds the slice, as id_run. A slice is one combination of the table's inherit_by columns, e.g.
id_period for lulc_data_t; the static period 0 is a slice of its own. Created as the view
<table>_nearest_v when a database is opened.

Interpolated by `ducklake_db$interpolate_sql()`, requiring
Columns:
- {`inherit_by`*}: the columns that form a slice, from the table's specification
Data sources:
- {slices_read_expr}: the slices each run holds, a row for each at least once: the index of
  slices, or the table itself
*/
select
  l.id_run_origin,
  {`inherit_by`*},
  arg_min(s.id_run, l.inheritance_distance) as id_run
from
  dl_db.runs_lineage_v l
  inner join {slices_read_expr} s using (id_run)
group by
  l.id_run_origin,
  {`inherit_by`*}
