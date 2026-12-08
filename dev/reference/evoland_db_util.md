# Utility functions and methods for `evoland_db`

Factored out utility functions and methods specifically used in
conjunction with `evoland_db` and its subclasses.

## Usage

``` r
get_evoland_db_read_expr(self, super, table_name, id_run)

map_evoland(items, worker_fun, parent_db, compute = "default", ...)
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

- items:

  A list of items to iterate over

- worker_fun:

  A function to apply to each item, with signature
  `worker_fun(item, db, ...)`.

- parent_db:

  An
  [evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  instance: passed to the worker in the serial case, and giving the
  catalog and data path the daemons connect to otherwise.

- compute:

  Name of the mirai compute profile to run on, see
  [`mirai::daemons()`](https://mirai.r-lib.org/reference/daemons.html).
  The default profile, `"default"`, runs serially while it has no
  daemons; any other profile must have daemons set. `NULL` always runs
  serially.

- ...:

  Additional arguments passed to `worker_fun`.

## Value

A SQL expression string to read most specific data for slice

A list of results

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

- `map_evoland()`: Apply a worker function to each item, on mirai
  daemons when they are set and serially otherwise, and return the
  results once all items are done.

  Turn parallelism on with
  [`mirai::daemons()`](https://mirai.r-lib.org/reference/daemons.html),
  e.g. `mirai::daemons(4)`, and off with `mirai::daemons(0)`; nothing
  else changes. With daemons set for `compute`, each daemon opens one
  connection to the same catalog and data files as `parent_db` and
  reuses it for every item it is given; evoland.plus must be installed
  where the daemons run. DuckDB on each daemon gets an equal share of
  its machine's cores, so that the daemons together do not oversubscribe
  it. Without daemons, the worker gets `parent_db` itself. Workers must
  not rely on anything but the item and the database: an item carries
  the run it is for.
