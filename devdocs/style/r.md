# R style

Base: the [tidyverse style guide](https://style.tidyverse.org/), as enforced by air (`air.toml`, line width 100).
This file covers what those don't decide, and where this package deliberately differs.

## Dependencies

- `glue` is the one tidyverse-adjacent package in use; it is stable and used throughout.
- Packages needed by one optional feature go in `Suggests` and are checked with `require_suggested(package, purpose)` (`R/util.R`) at the start of the feature.
- Call imported functions as `pkg::fun()`. Use `@importFrom` (in `R/init.R`) only for operators and NSE symbols, such as data.table specials like `:=` and `%chin%`.

## Naming

| Thing               | Pattern                     | Example                                    |
| ------------------- | --------------------------- | ------------------------------------------ |
| Table class         | `<entity>_t`                | `periods_t`, `trans_meta_t`                |
| Function on a table | see [Functions](#functions) | `as_periods_t()`, `derive_trans_meta_t()`  |
| Rcpp export         | `<name>_cpp`                | `neighbor_counts_cpp()`                    |
| Constant            | `SCREAMING_SNAKE_CASE`      | `TRANSIENT_CATALOG_ERRORS`                 |

Column names are part of the database schema and therefore of the API; see [Schema names](#schema-names).

- Identifiers are `id_<entity>`, where `<entity>_t`, `<entity>s_t` or `<entity>_meta_t` is the table they identify: `id_run`, `id_coord`, `id_lulc`. `devdocs/er_diagram.R` relies on this to find foreign keys.
- A second reference to the same table adds a role: `parent_id_run`, `id_coord_origin`, `id_lulc_anterior`/`id_lulc_posterior`. Reuse the role suffix already established for that column; don't introduce new abbreviations (`_ant`, `_prev`).
- Booleans are `is_*` or `has_*`; counts are `n_*`; quantities with a fixed unit carry it as a suffix (`period_length_d`).

## Syntax

- Pipe with the native `|>`, using the `_` placeholder for non-first arguments: `grep(pattern = "_t$", x = _)`.
- Don't name an intermediate result that is only used on the next line; continue the pipe instead, and give the rationale in a short comment where it isn't obvious. The flow of data should be visible in the shape of the code:

  ```r
  named_table_out <-
    named_table_in |>
    transformation() |>
    # keep only the cells that can still change
    filter_step() |>
    ...
  ```
- `\(x)` for one-line anonymous functions, `function(x) { ... }` when the body spans lines.
- Subset lists and data.frame columns with `[["name"]]`, not `$name`, which partially matches. `$` is for R6 members (`self$connection`, `db$runs_t`).

## data.table

- Work by reference: `setDT()`, `setorder()`, `setcolorder()`, `setattr()`, `:=`, `set()`. Copy (`data.table::copy()`) only when the caller's object must not change, and say so in a comment.
- Columns used in non-standard evaluation (`i`, `j`, `by`, `on`) must be declared in `utils::globalVariables()` in `R/init.R`, or R CMD check reports a NOTE. Regenerate the list with `tools:::.check_code_usage_in_package("evoland.plus")`.
- Inside `[...]`, a column shadows a variable of the same name, so `runs[id_run %in% id_run]` compares the column with itself. Pass such a variable in through `env`, wrapped in `I()` so that its value is substituted rather than a symbol, instead of renaming it:

  ```r
  runs[.(ids), on = "id_run", rng_seed, env = list(ids = I(id_run))]
  ```
- As with pipes, chained `data.table[column == "a", column := "b"][,.(column, column2)]` statements should be visually structured like so:
  
  ```r
  assignment <- 
    data.table[
      column == "a", 
      column := "b"
    ][,
      .(
        column, 
        column2
      )
    ]
  ```
  

## Errors and messages

These use R's own `message()`, `warning()` and `stop()` for now; a logging tool with levels and timestamps is planned in ethzplus/evoland.plus#75.


- Assertions use the named `stopifnot()` form; the name is the message the user sees:

  ```r
  stopifnot(
    "id_run must be scalar integerish or NULL" = is_scalar_integerish(y),
    "periods must not overlap" = nrow(overlapping) == 0
  )
  ```

- Check argument types with the predicates in `R/util.R` instead of spelling the test out: `is_integerish()`, `is_scalar_integerish()`, `is_scalar_numeric()`, `is_scalar_character()`, `is_scalar_logical()`. None of them accepts `NA`.

- Other errors use `stop(glue::glue(...), call. = FALSE)`, saying what was expected and what was found.
- Progress goes through `message()`, so callers can silence it with `suppressMessages()`; `cat()` is only for `print.*` methods. Indent sub-steps by two spaces.

## Table classes (`R/*_t.R`)

Every table follows the shape of `R/periods_t.R`:

1. `<ENTITY>_T <- table_spec(...)`: the table declared once, as data: its columns with their types and descriptions, in the canonical column order, its keys, partitions, and, for a run-scoped table, `inherit_by`, the columns that form one slice of inheritance through the run lineage. A `"list"` column also needs its DuckDB type in `list_types`, since tables are created empty. `index_slices` keeps an index of these slices, for a large table. Add the spec to `EVOLAND_SCHEMA` (`R/evoland_db.R`); the ER diagram, the column tables in `devdocs/design/database.md` and the reads through the lineage are derived from the registry.
2. `as_<entity>_t(x)`: an S3 generic whose default method is `as_table_t(x, <ENTITY>_T)`, which builds an empty table if `x` is missing, casts every column, adds missing ones, sets the column order and finishes with `as_ducklake_db_t()`, which calls `validate()`. Derived columns are computed in its `derive` function.
3. Optionally further `as_<entity>_t()` methods, building the table from another kind of object, such as a specification list or a raster, and ending with the default method; or a constructor named after the table that builds it from parameters, such as `periods_t()`.
4. `validate.<entity>_t(x, ...)`: only for a table with invariants of its own: `NextMethod()`, the invariants in one named `stopifnot()`, return `x`. Columns, types and keys are already guaranteed by `as_table_t()`.
5. `print.<entity>_t(x, nrow = 10, ...)`: `return(NextMethod())` unless `has_spec_cols(x, <ENTITY>_T)`, since a table derived with `[` keeps the class; otherwise `cat()` a short summary, then `NextMethod(nrow = nrow, ...)`, then `invisible(x)`.

## Functions

A function's name says what it does, and so whether it touches the database:

| What it does                                               | Form                                                         |
| ---------------------------------------------------------- | ------------------------------------------------------------ |
| Build a table from R objects, without a database           | `as_<entity>_t(x)`, an S3 generic dispatching on `x`         |
| Build a table from parameters, without a database          | `<entity>_t(...)`                                            |
| Derive a table from the database, for the caller to commit | `derive_<entity>_t(db, ...)`                                 |
| Fit models, for the caller to commit                       | `fit_*_models(db, ...)`                                      |
| Read derived data that is never stored                     | `<name>_v(db, ...)`, or an active binding without parameters |
| Run a workflow step that writes to the database            | `add_*()`, `predict_*()`, `allocate()`                       |
| Convert to or from another package's type                  | that package's generic                                       |

- `derive_*`, `fit_*` and `*_v` leave the database as it is; the caller commits what they return: `db$trans_meta_t <- derive_trans_meta_t(db)`.
- `add_*`, `predict_*` and `allocate()` commit and return invisibly.
- Conversions are methods for the other package's generic, not functions of our own: `as_coords_t()` for a `SpatRaster`, a `terra::rast()` method for a table. Don't write a generic for a workflow step that has one method.
- terra's generics are S4: a method for a table class needs the class registered with `methods::setOldClass()` first, so that it wins over terra's method for data.frames (`R/util_terra.R`).

## R6 classes and functions on the database

- `evoland_db` keeps what belongs to the database object itself: the table bindings (`db$lulc_data_t`), the storage methods of `ducklake_db` (`$commit()`, `$fetch()`, `$get_query()`, `$execute()`, `$transaction()`, `$checkpoint()`, ...), `$get_read_expr()`, and the views without parameters, as active bindings (`db$lulc_meta_long_v`).
- Everything else is an exported function taking the database first, named `db`, and defined next to the table it works on: the workflow steps (`fit_full_models(db, ...)`) and the views with parameters (`trans_v(db, id_run)`). Don't add a method to the class for them, and don't guard them with `inherits(db, ...)`; each has one signature and one help page.
- A function that caches a value derived from the database keeps it with `db$cached(key, compute, tables)`, listing every table `compute` reads. Don't reach into the object's private fields.
- Declare every member of an R6 class in its class body, never with `$set()`: roxygen documents an R6 class only from the file that defines it.
- Group members with section comments (`## Public Methods ----`), which editors show in their outline.
- A view longer than a few lines of SQL keeps its query in `inst/<name>.sql`, see [sql.md](sql.md).

## Schema names

Table names, column names, column types and key columns are read by external tools through the DuckLake catalog.
Don't rename or retype a column, or change a table's keys, as a side effect of other work; make it its own change.
Check the existing `R/*_t.R` files for a column that already means the same thing before adding one.

## Documentation (roxygen)

- Run `roxygen2::roxygenize()` after changing any `#'` block and commit the resulting `man/` and `NAMESPACE` changes.
- For tables, `@return` lists every column with its meaning, in the canonical column order. It is generated from the table's spec with `#' @eval table_spec_rd(<ENTITY>_T)`; edit the descriptions there.
- Group a table's functions on one help page with `@name <entity>_t`. Much of the existing documentation uses `@describeIn` for the other functions; treat that as legacy and prefer a manual structure with sections that fit the content, see [prose.md](prose.md#roxygen).
- Documented internal helpers get `@keywords internal`.

## Tests

See `AGENTS.md` for where tests go. In addition:

- Prefer `expect_equal()` against a literal table (`data.table::rowwiseDT()` keeps it readable) over many scalar checks.
- Fixtures are generated by `data-raw/test_fixtures.R` into `R/sysdata.rda`. Add a test that regenerates a fixture and compares it, so the stored copy cannot go stale.
