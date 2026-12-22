# R6 Base Class for DuckLake-Backed Storage

A domain-agnostic R6 class that provides an interface to a folder-based
data storage system. An in-memory [DuckDB](https://duckdb.org/) instance
attaches a [DuckLake](https://ducklake.select/) catalog, so that writes
are atomic and readers see snapshot-isolated data even while other
processes are writing. This class can be inherited by domain-specific
database classes.

By default a database is one self-contained folder: the catalog lives in
SQLite at `<path>/catalog.sqlite` and the parquet data files at
`<path>/data/`. The folder can be moved or copied while no connection to
it is open. Passing `catalog` and/or `data_path` puts either half
somewhere else, such as a shared PostgreSQL catalog or an S3 bucket.

## Public fields

- `connection`:

  DBI connection object to an in-memory DuckDB database

- `catalog`:

  Character string, the DuckLake catalog connection, e.g.
  `"sqlite:<path>/catalog.sqlite"`

- `data_path`:

  Character string, where DuckLake writes its data files

- `read_only`:

  If true, the catalog is attached read-only

- `retry_timeout`:

  Numeric, how long in seconds to keep retrying a contended catalog
  operation before giving up.

- `retry_wait`:

  Numeric, base wait in seconds for the retry backoff, which doubles per
  attempt up to 64 times this

- `retry_max`:

  Integer, maximum number of attempts in case something retries faster
  than `retry_timeout` can measure.

- `binding_timeout`:

  Numeric or `NULL`, how long in seconds a read through a table binding
  may take before it is interrupted with an error; `NULL` never
  interrupts. See `initialize()`.

## Methods

### Public methods

- [`ducklake_db$new()`](#method-ducklake_db-initialize)

- [`ducklake_db$execute()`](#method-ducklake_db-execute)

- [`ducklake_db$get_query()`](#method-ducklake_db-get_query)

- [`ducklake_db$interpolate_sql()`](#method-ducklake_db-interpolate_sql)

- [`ducklake_db$row_count()`](#method-ducklake_db-row_count)

- [`ducklake_db$list_tables()`](#method-ducklake_db-list_tables)

- [`ducklake_db$fetch()`](#method-ducklake_db-fetch)

- [`ducklake_db$get_table_metadata()`](#method-ducklake_db-get_table_metadata)

- [`ducklake_db$delete_from()`](#method-ducklake_db-delete_from)

- [`ducklake_db$commit()`](#method-ducklake_db-commit)

- [`ducklake_db$transaction()`](#method-ducklake_db-transaction)

- [`ducklake_db$cached()`](#method-ducklake_db-cached)

- [`ducklake_db$checkpoint()`](#method-ducklake_db-checkpoint)

- [`ducklake_db$print()`](#method-ducklake_db-print)

- [`ducklake_db$next_id()`](#method-ducklake_db-next_id)

- [`ducklake_db$get_read_expr()`](#method-ducklake_db-get_read_expr)

- [`ducklake_db$clone()`](#method-ducklake_db-clone)

------------------------------------------------------------------------

### `ducklake_db$new()`

Initialize a new ducklake_db object

#### Usage

    ducklake_db$new(
      path = NULL,
      read_only = FALSE,
      extensions = character(0),
      catalog = NULL,
      data_path = NULL,
      sqlite_journal_mode = "wal",
      expire_older_than = NULL,
      delete_older_than = NULL,
      binding_timeout = 2
    )

#### Arguments

- `path`:

  Character string. Path to the data folder. Only needed for the halves
  of the database that are derived from it, so it may be omitted when
  both `catalog` and `data_path` are given.

- `read_only`:

  Logical. If true, the catalog is attached read-only.

- `extensions`:

  Character vector of additional DuckDB extensions to load

- `catalog`:

  Character string. DuckLake catalog connection; defaults to SQLite at
  `<path>/catalog.sqlite`. Anything DuckLake accepts works, e.g.
  `"postgres:dbname=evoland host=..."`. See [Choosing a catalog
  database](https://ducklake.select/docs/stable/duckdb/usage/choosing_a_catalog_database)

- `data_path`:

  Character string. Where DuckLake writes its data files; defaults to
  `<path>/data/`. May be remote, e.g. `"s3://bucket/prefix/"`. See
  [Choosing
  storage](https://ducklake.select/docs/stable/duckdb/usage/choosing_storage)

- `sqlite_journal_mode`:

  Character string, the journal mode to put a SQLite catalog in;
  [`wal`](https://www.sqlite.org/wal.html) by default, because the
  default rollback journal lets one writer block every other process's
  *reads* of the catalog. `NULL` leaves the catalog as it is. Ignored
  for catalogs that are not SQLite or when attaching read-only. Readers
  adapt to whatever journal mode they find.

- `expire_older_than, delete_older_than`:

  Retention for `$checkpoint()`, as an interval DuckDB reads, e.g.
  `"7 days"`: how old a snapshot must be before it is expired, and how
  old an unreferenced file must be before it is deleted. Stored in the
  catalog but can be overwritten by passing. Default to NULL, discarding
  nothing.

- `binding_timeout`:

  Numeric or `NULL`, how long in seconds a read through a table binding
  (`db$<table>`) may take before it is interrupted with an error;
  default 2. Table bindings are an interactive view into the database,
  so a read that takes longer is most likely a large table read whole by
  accident. `$fetch()` has no limit. `NULL` never interrupts.

#### Returns

A new `ducklake_db` object

------------------------------------------------------------------------

### `ducklake_db$execute()`

Execute a SQL statement. Retried on catalog lock contention, except
inside a transaction, which `$transaction()` retries as a whole instead.
Statements that open or close a transaction are refused.

#### Usage

    ducklake_db$execute(statement, ..., .open = "{", .close = "}")

#### Arguments

- `statement`:

  A SQL statement, interpolated with
  [`glue::glue_sql()`](https://glue.tidyverse.org/reference/glue_sql.html)
  in the caller's environment: `{value}` is quoted as a value,
  `` {`name`} `` as an identifier, `` {`names`*} `` as a comma-separated
  list of them, and a
  [`DBI::SQL()`](https://dbi.r-dbi.org/reference/SQL.html) object – such
  as `$get_read_expr()` returns – inserted as is. A statement already
  built with
  [`glue::glue()`](https://glue.tidyverse.org/reference/glue.html) or
  [`glue::glue_sql()`](https://glue.tidyverse.org/reference/glue_sql.html)
  is also passed through as is.

- `...`:

  Values for the interpolation, as with
  [`glue::glue_sql()`](https://glue.tidyverse.org/reference/glue_sql.html).

- `.open, .close`:

  default `{, }`; forwarded to
  [`glue::glue_sql()`](https://glue.tidyverse.org/reference/glue_sql.html).

#### Returns

Number of rows affected by statement

------------------------------------------------------------------------

### `ducklake_db$get_query()`

Execute a SQL query and return results. Reading contends for the catalog
lock too; queries are retried on the same terms as writes.

#### Usage

    ducklake_db$get_query(
      statement,
      ...,
      as_atomic = FALSE,
      .open = "{",
      .close = "}"
    )

#### Arguments

- `statement`:

  A SQL query statement, interpolated as in `$execute()`.

- `...`:

  Values for the interpolation, as with
  [`glue::glue_sql()`](https://glue.tidyverse.org/reference/glue_sql.html).

- `as_atomic`:

  Logical. If true, return the single column the query selects as a
  plain vector rather than a one-column data.table.

- `.open, .close`:

  Interpolation delimiters, as in `$execute()`.

#### Returns

A data.table with query results, or a vector if `as_atomic`

------------------------------------------------------------------------

### `ducklake_db$interpolate_sql()`

Interpolate a SQL statement or fragment against this connection, as
`$execute()` and `$get_query()` do: with
[`glue::glue_sql()`](https://glue.tidyverse.org/reference/glue_sql.html),
so that values are quoted as literals and identifiers rather than
pasted. Use it to compose fragments for a larger statement.

#### Usage

    ducklake_db$interpolate_sql(
      statement,
      ...,
      .open = "{",
      .close = "}",
      .envir = parent.frame()
    )

#### Arguments

- `statement`:

  A SQL statement or fragment. `{value}` is quoted as a value,
  `{value*}` as a comma-separated list of them, `` {`name`} `` as an
  identifier, `` {`names`*} `` as a comma-separated list of them, and a
  [`DBI::SQL()`](https://dbi.r-dbi.org/reference/SQL.html) object – such
  as this method or `$get_read_expr()` returns – inserted as it stands.
  A statement already built with
  [`glue::glue()`](https://glue.tidyverse.org/reference/glue.html) or
  [`glue::glue_sql()`](https://glue.tidyverse.org/reference/glue_sql.html)
  is returned as it is, since a second pass would trip over braces that
  arrived in the data.

- `...`:

  Values for the interpolation, as with
  [`glue::glue_sql()`](https://glue.tidyverse.org/reference/glue_sql.html).

- `.open, .close`:

  Interpolation delimiters, for a statement whose own syntax needs the
  braces.

- `.envir`:

  Environment to look up the placeholders not given in `...`; the
  caller's by default.

#### Returns

The interpolated statement, a
[`DBI::SQL()`](https://dbi.r-dbi.org/reference/SQL.html) object

------------------------------------------------------------------------

### `ducklake_db$row_count()`

Get row count for a table; returns 0 if table does not exist

#### Usage

    ducklake_db$row_count(table_name, where = NULL)

#### Arguments

- `table_name`:

  Character string. Name of the table to query.

- `where`:

  Character string. Optional WHERE clause, e.g. `"id_run = 2"`.

#### Returns

Integer number of rows

------------------------------------------------------------------------

### `ducklake_db$list_tables()`

List all tables in storage

#### Usage

    ducklake_db$list_tables(include_internal = FALSE)

#### Arguments

- `include_internal`:

  Logical. If true, also list auxiliary tables this class constructs.

#### Returns

Character vector of table names

------------------------------------------------------------------------

### `ducklake_db$fetch()`

Fetch data from a table

#### Usage

    ducklake_db$fetch(table_name, cols = NULL, where = NULL, limit = NULL, ...)

#### Arguments

- `table_name`:

  Character string. Name of the table to query.

- `cols`:

  Character vector of column names to read; `NULL` (default) reads all.

- `where`:

  Character string. Optional WHERE clause for the SQL query (e.g.
  `id_pred in (0,4,5)`)

- `limit`:

  Integer. Optional limit on number of rows to return.

- `...`:

  Passed to `$get_read_expr()`, e.g. the `id_run` that
  [evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  takes.

#### Returns

A data.table

------------------------------------------------------------------------

### `ducklake_db$get_table_metadata()`

Get table metadata, stored as a comment on the catalog table. A table
with no metadata, and one that does not exist, both return an empty list

#### Usage

    ducklake_db$get_table_metadata(table_name)

#### Arguments

- `table_name`:

  Character string. Name of the table to query.

#### Returns

Named list

------------------------------------------------------------------------

### `ducklake_db$delete_from()`

Delete rows from a table

#### Usage

    ducklake_db$delete_from(table_name, where = NULL)

#### Arguments

- `table_name`:

  Character string. Name of the table to delete from.

- `where`:

  Character string. Optional WHERE clause; if NULL, deletes all rows.

#### Returns

Number of rows deleted

------------------------------------------------------------------------

### `ducklake_db$commit()`

Commit data using overwrite, append, or upsert modes. Handles metadata
from R attributes. The
[ducklake_db_t](https://ethzplus.github.io/evoland.plus/dev/reference/as_ducklake_db_t.md)
class is best for setting partitioning, key columns, map columns, and
other attributes stored as table comments / metadata. "overwrite"
replaces the table's metadata with that of `x`. "append" and "upsert"
keep the stored metadata, but use the key and map columns that `x`
declares for this commit.

#### Usage

    ducklake_db$commit(x, table_name, method = c("overwrite", "append", "upsert"))

#### Arguments

- `x`:

  Any data.frame; use
  [as_ducklake_db_t](https://ethzplus.github.io/evoland.plus/dev/reference/as_ducklake_db_t.md)
  for setting constraints. If character, treated as an in-DuckDB-memory
  table or view name.

- `table_name`:

  Target table name to commit to.

- `method`:

  Character, one of "overwrite", "append", "upsert" (upsert being an
  update for existing rows, and insert for new rows). "overwrite"
  replaces the table's schema along with its data. "append" and "upsert"
  add the columns of `x` that the table does not have yet, as an
  `alter table ... add column`, which leaves the data files alone, so
  existing rows read `NULL` in them.

#### Returns

Number of rows written

------------------------------------------------------------------------

### `ducklake_db$transaction()`

Evaluate `expr` as a single DuckLake transaction, so that a block of
reads/writes either all land or none do. On failure part-way through, DB
state is rolled back and no harm is done. Contention is retried by
re-evaluating the whole block, so `expr` is safe to run more than once –
it re-reads whatever it derived its writes from.

#### Usage

    ducklake_db$transaction(expr)

#### Arguments

- `expr`:

  Code to evaluate inside the transaction

#### Returns

The value of `expr`

------------------------------------------------------------------------

### `ducklake_db$cached()`

Keep a value derived from the database for as long as the catalog has
not changed under it. The value is stored on this connection under
`key`, together with the snapshot it was computed at. A later call
returns it unless a newer snapshot changed one of `tables`, or, with
`tables = NULL`, unless there is any newer snapshot. A change the
snapshot record does not attribute to a table, such as a new schema or
view, counts as changing every table, as does a gap left by expired
snapshots. Checking costs one query of the catalog's latest snapshot per
call, and a second one only if there is a newer snapshot; it pays off
for values that take more than a few queries to compute.

Inside `$transaction()`, the snapshot does not show the transaction's
own writes, so `compute` is always evaluated and nothing is stored.

#### Usage

    ducklake_db$cached(key, compute, tables = NULL)

#### Arguments

- `key`:

  Character, the name the value is stored under

- `compute`:

  An expression giving the value; it is lazily evaluated, so only on a
  miss

- `tables`:

  Character vector of the tables `compute` reads, or `NULL` for any
  table

#### Returns

The stored or computed value

------------------------------------------------------------------------

### `ducklake_db$checkpoint()`

Run DuckLake's `CHECKPOINT`, which flushes inlined data, expires
snapshots, merges adjacent files, rewrites files with many deletes, and
removes the files left unreferenced.

Every commit adds a snapshot and leaves the files it superseded in
place, and DuckLake deletes neither on its own, so a long run grows
without bound until this is called.

How much is discarded is governed by the `expire_older_than` and
`delete_older_than` options, set on the database (see `$new()`). Left
unset they keep everything, so checkpointing an unconfigured database
compacts but deletes nothing. Expiring a snapshot gives up time travel
to it, and anything still reading at one loses the files under it, so
set a retention that covers the readers you expect.

#### Usage

    ducklake_db$checkpoint()

#### Returns

Snapshot counts before and after, invisibly

------------------------------------------------------------------------

### `ducklake_db$print()`

Print method for ducklake_db

#### Usage

    ducklake_db$print(subheaders = character(0), ...)

#### Arguments

- `subheaders`:

  optional character vector; insert as subheaders lines

- `...`:

  Not used

#### Returns

self (invisibly)

------------------------------------------------------------------------

### `ducklake_db$next_id()`

Use inside `$transaction()`: Safely hand out the next value of an
integer id, such that two processes allocating at once cannot both get
the same one. Is not a DuckLake native feature; employs an auxiliary
table for row-level locks to ensure uniqueness.

#### Usage

    ducklake_db$next_id(table_name, column_name, n = 1L)

#### Arguments

- `table_name`:

  Character string, the table the id belongs to.

- `column_name`:

  Character string, the id column.

- `n`:

  Integer, how many consecutive ids to reserve.

#### Returns

Integer vector of length `n`, the allocated ids. Side effect: increment
counter in DB.

------------------------------------------------------------------------

### `ducklake_db$get_read_expr()`

Get SQL expression to read a table, potentially with additional
filtering applied.
[evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
uses it to inject its own state based filter.

#### Usage

    ducklake_db$get_read_expr(table_name, ...)

#### Arguments

- `table_name`:

  Character string table name

- `...`:

  Ignored here; lets subclasses add their own filters, see
  [evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)

#### Returns

Character string SQL expression

------------------------------------------------------------------------

### `ducklake_db$clone()`

The objects of this class are cloneable with this method.

#### Usage

    ducklake_db$clone(deep = FALSE)

#### Arguments

- `deep`:

  Whether to make a deep clone.

## Examples

``` r
# needs a reachable PostgreSQL catalog and bucket credentials, so not run
if (FALSE) { # \dontrun{
ducklake_db$new(
  path = "scratch",
  catalog = "postgres:dbname=evoland host=catalog.example.org",
  data_path = "s3://evoland/lake/"
)
} # }
```
