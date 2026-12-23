# Package structure

The data model in [database.md](database.md) could in principle be written by any software that speaks DuckLake.
Statistical model objects (random forests, regressions) have no language-agnostic representation, though, so the logic that fits and applies them is tied to one environment: an R package making use of parts of the [mlr3 ecosystem](https://mlr-org.com/).
It follows the conventions of [r-pkgs.org](https://r-pkgs.org/).
For where each kind of file lives, see the project layout in [AGENTS.md](../../AGENTS.md).

## Classes

### `ducklake_db`: generic storage

An [R6](https://r6.r-lib.org/) class (`R/ducklake_db.R`) that knows nothing about land use.
It opens a DuckLake catalog in an in-memory DuckDB connection and moves `data.table`s in and out of it: `$commit()` (append, upsert or overwrite, with an explicit uniqueness check), `$fetch()`, `$execute()` and `$get_query()` (with `glue_sql()` interpolation), `$transaction()`, and `$next_id()` for allocating ids.

Writes to the catalog can collide when several processes share a database.
DuckLake retries conflicting commits itself, but not contention on the catalog's own lock, so `ducklake_db` wraps every catalog operation in a retry. The wait before each attempt is drawn uniformly between zero and a ceiling that doubles per attempt up to 64 times `retry_wait` (exponential backoff with full jitter), until `retry_timeout` or `retry_max` is reached.
Which errors count as transient depends on the catalog backend; they are listed in `TRANSIENT_CATALOG_ERRORS`.

Keeping this layer generic means it can be tested on its own (`test_db_ducklake.R`) and reused outside `evoland.plus`; it might eventually be spun out into a package of its own.

### `evoland_db`: the domain database

`evoland_db` (`R/evoland_db.R`) inherits from `ducklake_db` and adds the land use domain:

- an active binding per table (`db$periods_t`), which reads the table on get and validates and commits on assignment; tables that define the model's frame (`coords_t`, `periods_t`) can be written only once, the others are upserted;
- the views without parameters, as active bindings (`db$lulc_meta_long_v`), see [database.md](database.md#views);
- reads through the run lineage: `$get_read_expr(table_name, id_run)` reads each slice of a run-scoped table from the closest run in the lineage of `id_run` that holds it. Without `id_run`, it reads the rows of every run as stored.

The `evoland_db` class holds storage, tables and views that read like tables, i.e. are non-parametrized.
Every interaction with the database more complex than that is an exported function taking the database as its first argument, either defined next to the table it works on (e.g. views with parameters (`pred_wide_v(db, ...)`)) or as one of the workflow steps, from ingesting predictors (`add_predictor(db, ...)`) through fitting models (`fit_full_models(db, ...)`) and predicting transition potentials (`predict_trans_pot(db, ...)`) to allocating (`allocate(db, ...)`).
Each has one signature and one help page, documented like any R function.
The class body declares all of its members in `R/evoland_db.R`, none with `$set()`, because roxygen documents an R6 class only from a single file.

A function that derives a value from the database can cache it using `db$cached()` if it is likely to read the same data again, such as the neighbor counts `pred_wide_v()` reads for every transition from one class.
The database object stores it and drops it when a new snapshot changes one of the tables it was read from, whichever connection wrote that snapshot.
Checking costs one query of the catalog's latest snapshot, about as much as reading a table's metadata, so only values that take more than that to compute are worth caching.
This is the case for the run hierarchy and the grid every allocation context lays its land use out on.

### Table classes

Each table has an S3 class inheriting from `ducklake_db_t`, which inherits from `data.table`.
The class is defined in `R/<table>_t.R`, which holds:

- `<TABLE>_T`, a `table_spec()` declaring the table once, as data: its columns with their types and descriptions, its keys, partitioning and map columns, and, for a run-scoped table, `inherit_by`, the columns that form one slice of inheritance through the run lineage;
- `as_<table>_t()`, an S3 generic whose default method coerces any data.frame to the table its spec declares (`as_table_t()`): it casts the columns and declares the table's keys, partitioning and map columns as attributes. Further methods build the table from other objects: a specification list (`as_lulc_meta_t()`, `as_pred_meta_t()`) or a raster (`as_coords_t()`);
- optionally a constructor named after the table, which builds it from parameters (`periods_t(period_length_str = "P10Y", ...)`);
- `validate.<table>_t()`, which checks the declared columns and the invariants of the table (non-overlapping periods, a base run), called by every constructor;
- `print.<table>_t()`, which prints a summary before the data, as long as the table has the columns its spec declares.

The registry `EVOLAND_SCHEMA` (`R/evoland_db.R`) lists every spec.
`evoland_db` reads from it which tables are run-scoped and how, and `devdocs/er_diagram.R` generates the ER diagram and the column tables of [database.md](database.md) from it; the help pages list the columns from the same specs.
Because `ducklake_db` reads keys and partitioning from the attributes, the schema is defined in R, one file per table, and `ducklake_db` itself needs no knowledge of it.
This also leaves room for ad-hoc adaptations in a specific analysis: a table can carry an additional column that is useful in one scenario while keeping the guarantees of the schema, and entirely new tables can be committed with `as_ducklake_db_t()` or even as a plain `data.table`.
Only the large per-coordinate tables (`coords_t`, `lulc_data_t`, `pred_data_t`, `trans_pot_t`) reject additional columns.

## Allocation backends

Allocation (placing the projected quantity of change in space) runs through one entry point, `allocate()` (`R/allocate.R`).
For each period it predicts the transition potentials if needed, gathers everything an allocator reads into an allocation context (anterior land use, adjusted potentials, viable transitions, quantity of change, allocation parameters, and on demand a raster grid), hands the context to the allocator, and commits the posterior land use, from which the neighbor predictors of the next period are counted.
An allocator is a specification (`alloc_*_spec()`) holding its arguments and a function from context to posterior land use; it does not touch the database.
There are three interchangeable allocators:

- A C++ implementation of the CLUMPY allocation methods (`R/alloc_clumpy.R`, `src/alloc_clumpy.cpp`), which runs everywhere R does. It reimplements the stochastic patch allocation of [CLUMPY](https://github.com/mmyrte/clumpy); that repository also documents the reimplementation effort and the comparison against the original.
- A greedy rank-and-fill allocator (`R/alloc_greedy.R`), which fills each transition's demand with the cells of highest potential. It is deterministic and has no patch geometry, which makes it a useful baseline for the stochastic allocators.
- [Dinamica EGO](https://dinamicaego.com/) (`R/alloc_dinamica.R`), run as an external process with models in `inst/dinamica_models/`. It is the established reference, but only runs on Linux x86 and is optional.

All three are given the same demand, `rate * n_anterior` cells per transition, rounded per anterior class; how closely they meet it differs, see `?allocate`.

## Dependencies

Owing to the complexity of this software, there are quite some dependencies. They were selected in the hope that they would be maintained for a long time into the future.

| Package               | Why                                                                 |
| --------------------- | ------------------------------------------------------------------- |
| `data.table`          | In-memory tables; modified by reference, fast for millions of cells |
| `DBI`, `duckdb`       | Database access; DuckDB provides the DuckLake extension             |
| `R6`                  | Reference semantics for the database classes                        |
| `terra`               | Raster and vector I/O and processing                                |
| `mlr3`, `mlr3filters` | Model fitting, tuning, and feature selection behind one interface   |
| `mirai`               | Fitting, scoring and allocating on parallel processes               |
| `qs2`                 | Fast serialization of model objects into blob columns               |
| `Rcpp`                | C++ for the neighbor search and allocation loops                    |
| `glue`                | String and SQL interpolation                                        |
| `curl`                | Robust downloads of predictor sources                               |

Learners (`rpart`, for demonstrations, see ethzplus/evoland.plus#80), solvers (`lpSolve`), `processx` (for Dinamica) and the documentation and test tooling are in `Suggests` and checked for when needed.
See [../style/r.md](../style/r.md#dependencies) for the rules on adding dependencies.
