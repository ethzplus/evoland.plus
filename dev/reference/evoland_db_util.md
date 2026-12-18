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
  stored.

## Value

A SQL expression for a subquery with the columns of the table

## Functions

- `get_evoland_db_read_expr()`: Gets the read expression for a given
  table as one run reads it through its lineage, see
  `inst/lineage_read.sql`: per slice of the table, the rows of the
  closest run in the lineage that holds it. Whether a table is
  run-scoped, and which columns form one slice, is the `inherit_by` of
  its
  [`table_spec()`](https://ethzplus.github.io/evoland.plus/dev/reference/ducklake_db_utils.md)
  in `EVOLAND_SCHEMA`; a table that is not in the registry is run-scoped
  if its stored metadata carries `inherit_by`. A table that is not
  run-scoped is read as stored.
