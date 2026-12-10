# Utility functions and methods for `evoland_db`

Factored out utility functions and methods specifically used in
conjunction with `evoland_db` and its subclasses.

## Usage

``` r
get_evoland_db_read_expr(self, super, table_name, id_run)
```

## Arguments

- self:

  The `evoland_db` instance

- super:

  The superclass (parent class) environment.

- table_name:

  The name of the table to read from

- id_run:

  Integer, the run whose lineage is read; `NULL` reads every run as
  stored

## Value

A SQL expression string to read most specific data for slice

## Functions

- `get_evoland_db_read_expr()`: Gets the read expression for a given
  table, taking into account the run lineage. Whether a table is
  run-scoped, and which columns form one inheritance slice, is the
  `inherit_by` of its
  [`table_spec()`](https://ethzplus.github.io/evoland.plus/dev/reference/ducklake_db_utils.md)
  in `EVOLAND_SCHEMA`; a table that is not in the registry is run-scoped
  if its stored metadata carries `inherit_by`. A table that is not
  run-scoped, or a read without `id_run`, falls back to the default read
  expression. Otherwise, the read expression filters for `id_run` and
  its lineage, taking each slice from the closest run in the lineage
  that holds it.
