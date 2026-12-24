/*
A run-scoped table as every run reads it: per run (id_run_origin) and slice, the rows of the
nearest run of its lineage that holds the slice. The rows keep the id_run of the run that
stores them. Created as the view <table>_resolved_v when a database is opened.

Interpolated by `ducklake_db$interpolate_sql()`, requiring
Columns:
- {`inherit_by`*}: the columns that form a slice, from the table's specification
Data sources:
- {table_read_expr}: the table as stored, every run's own rows
- {nearest_read_expr}: see nearest_v.sql
*/
select
  n.id_run_origin,
  t.*
from
  {table_read_expr} t
  -- not a semi join, through which DuckDB does not reliably skip the files of other runs
  inner join {nearest_read_expr} n using (id_run, {`inherit_by`*})
