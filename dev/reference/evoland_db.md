# `evoland_db` - R6 Class for lulc data management

An R6 class that provides an interface to a folder-based data storage
system for the evoland.plus package. This class uses DuckDB for
in-memory SQL operations while persisting data to a DuckLake catalog on
disk.

Inherits from
[ducklake_db](https://ethzplus.github.io/evoland.plus/dev/reference/ducklake_db.md)
for generic database operations.

## See also

The workflow steps and the views that take parameters are functions
taking the database first, e.g.
[`add_predictor()`](https://ethzplus.github.io/evoland.plus/dev/reference/pred_data_t.md),
[`derive_trans_preds_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_preds_t.md),
[`fit_full_models()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_models_t.md),
[`predict_trans_pot()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_pot_t.md),
[`allocate()`](https://ethzplus.github.io/evoland.plus/dev/reference/allocate.md),
[`trans_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_v.md),
[`figure_of_merit_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/figure_of_merit_v.md).

## Super class

[`ducklake_db`](https://ethzplus.github.io/evoland.plus/dev/reference/ducklake_db.md)
-\> `evoland_db`

## Active bindings

- `coords_t`:

  Get or upsert
  [coords_t](https://ethzplus.github.io/evoland.plus/dev/reference/coords_t.md)

- `periods_t`:

  Get or upsert
  [periods_t](https://ethzplus.github.io/evoland.plus/dev/reference/periods_t.md)

- `lulc_meta_t`:

  Get or upsert
  [lulc_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_meta_t.md)

- `lulc_data_t`:

  Get or upsert
  [lulc_data_t](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_data_t.md)

- `pred_data_t`:

  Get or upsert
  [pred_data_t](https://ethzplus.github.io/evoland.plus/dev/reference/pred_data_t.md)

- `pred_meta_t`:

  Get or upsert
  [pred_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/pred_meta_t.md)

- `trans_meta_t`:

  Get or upsert
  [trans_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_meta_t.md)

- `trans_viability_t`:

  Get or upsert
  [trans_viability_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_viability_t.md)

- `trans_preds_t`:

  Get or upsert
  [trans_preds_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_preds_t.md);
  deselect a predictor by setting its `is_selected` to `FALSE`

- `trans_rates_t`:

  Get or upsert
  [trans_rates_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_rates_t.md)

- `trans_models_t`:

  Get or upsert
  [trans_models_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_models_t.md)

- `alloc_params_t`:

  Get or upsert
  [alloc_params_t](https://ethzplus.github.io/evoland.plus/dev/reference/alloc_params_t.md)

- `trans_pot_t`:

  Get or upsert raw transition potentials
  [trans_pot_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_pot_t.md).
  These are per-transition model probabilities stored by
  [`predict_trans_pot()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_pot_t.md).
  Use
  [`trans_pot_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_pot_v.md)
  for allocation-ready values.

- `reporting_t`:

  Get or upsert
  [reporting_t](https://ethzplus.github.io/evoland.plus/dev/reference/reporting_t.md)

- `runs_t`:

  Get or upsert
  [runs_t](https://ethzplus.github.io/evoland.plus/dev/reference/runs_t.md)

- `lulc_meta_long_v`:

  The land use metadata unrolled to one row per source class: `id_lulc`,
  `name`, `src_class`. Read-only.

- `pred_sources_v`:

  The distinct `url` and `md5sum` of the predictor sources in
  [pred_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/pred_meta_t.md).
  Read-only.

- `extent`:

  The spatial extent of
  [coords_t](https://ethzplus.github.io/evoland.plus/dev/reference/coords_t.md),
  as a
  [terra::SpatExtent](https://rspatial.github.io/terra/reference/SpatExtent-class.html).
  Read-only.

- `coords_minimal`:

  [coords_t](https://ethzplus.github.io/evoland.plus/dev/reference/coords_t.md)
  reduced to `id_coord`, `lon` and `lat`, keyed by `id_coord`, with the
  grid's `epsg`, extent and `resolution` as attributes. Read-only.

## Methods

### Public methods

- [`evoland_db$new()`](#method-evoland_db-initialize)

- [`evoland_db$get_read_expr()`](#method-evoland_db-get_read_expr)

- [`evoland_db$print()`](#method-evoland_db-print)

- [`evoland_db$clone()`](#method-evoland_db-clone)

Inherited methods

- [`ducklake_db$cached()`](https://ethzplus.github.io/evoland.plus/dev/reference/ducklake_db.html#method-cached)
- [`ducklake_db$checkpoint()`](https://ethzplus.github.io/evoland.plus/dev/reference/ducklake_db.html#method-checkpoint)
- [`ducklake_db$commit()`](https://ethzplus.github.io/evoland.plus/dev/reference/ducklake_db.html#method-commit)
- [`ducklake_db$delete_from()`](https://ethzplus.github.io/evoland.plus/dev/reference/ducklake_db.html#method-delete_from)
- [`ducklake_db$execute()`](https://ethzplus.github.io/evoland.plus/dev/reference/ducklake_db.html#method-execute)
- [`ducklake_db$fetch()`](https://ethzplus.github.io/evoland.plus/dev/reference/ducklake_db.html#method-fetch)
- [`ducklake_db$get_query()`](https://ethzplus.github.io/evoland.plus/dev/reference/ducklake_db.html#method-get_query)
- [`ducklake_db$get_table_metadata()`](https://ethzplus.github.io/evoland.plus/dev/reference/ducklake_db.html#method-get_table_metadata)
- [`ducklake_db$interpolate_sql()`](https://ethzplus.github.io/evoland.plus/dev/reference/ducklake_db.html#method-interpolate_sql)
- [`ducklake_db$list_tables()`](https://ethzplus.github.io/evoland.plus/dev/reference/ducklake_db.html#method-list_tables)
- [`ducklake_db$next_id()`](https://ethzplus.github.io/evoland.plus/dev/reference/ducklake_db.html#method-next_id)
- [`ducklake_db$row_count()`](https://ethzplus.github.io/evoland.plus/dev/reference/ducklake_db.html#method-row_count)
- [`ducklake_db$transaction()`](https://ethzplus.github.io/evoland.plus/dev/reference/ducklake_db.html#method-transaction)

------------------------------------------------------------------------

### `evoland_db$new()`

Initialize a new evoland_db object

#### Usage

    evoland_db$new(
      path = NULL,
      read_only = FALSE,
      catalog = NULL,
      data_path = NULL,
      sqlite_journal_mode = "wal",
      expire_older_than = NULL,
      delete_older_than = NULL,
      binding_timeout = 2,
      ...
    )

#### Arguments

- `path`:

  Character. Path to the data folder; may be omitted when both `catalog`
  and `data_path` are given, see
  [ducklake_db](https://ethzplus.github.io/evoland.plus/dev/reference/ducklake_db.md).

- `read_only`:

  Logical. Whether to update the reporting table upon initialization; if
  TRUE, the catalog is attached read-only.

- `catalog`:

  Character. DuckLake catalog connection, see
  [ducklake_db](https://ethzplus.github.io/evoland.plus/dev/reference/ducklake_db.md).

- `data_path`:

  Character. DuckLake data files location, see
  [ducklake_db](https://ethzplus.github.io/evoland.plus/dev/reference/ducklake_db.md).

- `sqlite_journal_mode`:

  Character. Journal mode for a SQLite catalog, see
  [ducklake_db](https://ethzplus.github.io/evoland.plus/dev/reference/ducklake_db.md).

- `expire_older_than, delete_older_than`:

  Retention for `$checkpoint()`, see
  [ducklake_db](https://ethzplus.github.io/evoland.plus/dev/reference/ducklake_db.md).

- `binding_timeout`:

  Seconds a read through a table binding may take, see
  [ducklake_db](https://ethzplus.github.io/evoland.plus/dev/reference/ducklake_db.md).

- `...`:

  Named values to record in
  [reporting_t](https://ethzplus.github.io/evoland.plus/dev/reference/reporting_t.md),
  the argument names as keys.

#### Returns

A new `evoland_db` object

------------------------------------------------------------------------

### `evoland_db$get_read_expr()`

Get SQL expression to read a table, respecting the run hierarchy. For
each data slice, returns data from the closest ancestor run that has it.

#### Usage

    evoland_db$get_read_expr(table_name, id_run = NULL)

#### Arguments

- `table_name`:

  Character string table name

- `id_run`:

  Integer, the run whose lineage is read. `NULL` (default) reads the
  rows of every run as stored, which is what the table bindings and
  `$fetch()` return.

#### Returns

Character string SQL expression (a composable subquery)

------------------------------------------------------------------------

### `evoland_db$print()`

Print method for evoland_db

#### Usage

    evoland_db$print(...)

#### Arguments

- `...`:

  passed to super\$print

------------------------------------------------------------------------

### `evoland_db$clone()`

The objects of this class are cloneable with this method.

#### Usage

    evoland_db$clone(deep = FALSE)

#### Arguments

- `deep`:

  Whether to make a deep clone.
