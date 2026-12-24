# Data model

## Overview

The analytic workflow is centrally managed around a relational database.
The database is a [DuckLake](https://ducklake.select/) catalog, accessed through an in-memory [DuckDB](https://duckdb.org/) instance, holding the tables described below.
By default a database is one folder: the catalog in `<path>/catalog.sqlite`, the data as Parquet files under `<path>/data/`.
The catalog can also live in PostgreSQL and the data in object storage (S3 and similar), so several machines can work on one database.

DuckLake was chosen over plain Parquet files because it gives atomic writes and snapshot isolation: several processes can write to one database concurrently, and a reader never sees a half-written table.
It supports no constraints, keys, or indexes so `ducklake_db$commit()` enforces key uniqueness itself.
Each table is declared once, as a `table_spec()` next to its `as_*_t()` constructor: its columns and their types, its keys, partitioning and map columns, and whether and how it is inherited along the run lineage.
The constructor, the reads through the lineage, the column lists in the help pages and the tables in this document are derived from that declaration; the registry of all of them is `EVOLAND_SCHEMA`.
Opening a database for writing creates the tables it does not have yet, and the views that read them through the run lineage, so a query can rely on every table being there, with its declared column types, before anything is written to it.
Changing a specification or a view does not change databases that already hold it.
The keys, partitioning, map columns and inheritance of each table are also stored in the catalog as the table's comment, one `key: "value1", "value2"` line each, so that other tools can read them.
An append or upsert that brings columns a table does not have adds them (`alter table ... add column`, which only touches the catalog; existing rows read `NULL`).
For the large per-coordinate tables (`coords_t`, `lulc_data_t`, `pred_data_t`, `trans_pot_t`), `as_table_t()` rejects undeclared columns, to keep those tables lean.
DuckLake also does not support ENUMs, so R factors are stored as strings and cast back by the `as_*_t()` constructors.

Because other tools may read and write the catalog, the schema should be considered to be part of the package's API; see [../style/r.md](../style/r.md#schema-names).

## Tables

Grouped by the [workflow](workflow.md) phase that writes them:

- Setup
  - `coords_t`: the spatial domain, one row per coordinate point
  - `periods_t`: the temporal domain, observed and extrapolated periods
  - `lulc_meta_t`: the LULC classes and the source classes they aggregate
- Data
  - `lulc_data_t`: observed (and later, allocated) LULC per coordinate and period
  - `pred_meta_t` + `pred_data_t`: predictor metadata and values
- Calibration
  - `trans_meta_t`: the transitions between classes and how often each was observed
  - `trans_viability_t`: whether each transition is viable for modeling, per run
  - `trans_preds_t`: which predictors each transition's model may use
  - `trans_models_t`: fitted transition potential models and their scores
- Allocation
  - `trans_demand_t`: demanded change per period and transition, as a rate
  - `trans_pot_t`: predicted transition potentials per coordinate
  - `alloc_params_t`: patch size and shape parameters per transition
- Bookkeeping
  - `runs_t`: the run hierarchy every run-dependent table is keyed on

<!-- BEGIN GENERATED ER DIAGRAM: run `Rscript devdocs/er_diagram.R`, do not edit -->
```mermaid
erDiagram
    alloc_params_t {
        int id_run PK, FK
        int id_trans PK, FK
        float mean_patch_size
        float patch_size_variance
        float patch_elongation
        float frac_expander
    }
    coords_t {
        int id_coord PK
        float lon
        float lat
    }
    lulc_data_t {
        int id_run PK, FK
        int id_coord PK, FK
        int id_lulc FK
        int id_period PK, FK
    }
    lulc_meta_t {
        int id_lulc UK
        string name PK
        string pretty_name
        string description
        list src_classes
    }
    periods_t {
        int id_period UK
        date start_date PK
        date end_date PK
        date mean_date
        int period_length_d
        bool is_extrapolated
    }
    pred_data_t {
        int id_run PK, FK
        int id_period PK, FK
        int id_pred PK, FK
        int id_coord PK, FK
        float value
    }
    pred_meta_t {
        int id_pred UK
        string name PK
        string pretty_name
        string description
        string orig_format
        list sources
        string unit
        list factor_levels
        factor data_type
        string fill_value
        map neighbor_relation
    }
    runs_t {
        int id_run PK
        int parent_id_run FK
        string description
        int rng_seed
        int id_period_eval_start
    }
    trans_demand_t {
        int id_run PK, FK
        int id_period PK, FK
        int id_trans PK, FK
        float rate
    }
    trans_meta_t {
        int id_trans UK
        int id_lulc_anterior PK, FK
        int id_lulc_posterior PK, FK
        int cardinality
        float frequency_rel
        float frequency_abs
    }
    trans_models_t {
        int id_run PK, FK
        int id_trans PK, FK
        string learner_id PK
        map learner_params
        list learner_spec
        map crossval_score
        list crossval_predictions
        list learner_full
    }
    trans_pot_t {
        int id_run PK, FK
        int id_trans PK, FK
        int id_period_post PK, FK
        int id_coord PK, FK
        float value
    }
    trans_preds_t {
        int id_run PK, FK
        int id_pred PK, FK
        int id_trans PK, FK
        bool is_selected
    }
    trans_viability_t {
        int id_run PK, FK
        int id_trans PK, FK
        bool is_viable
    }

    alloc_params_t }o--|| runs_t : "id_run"
    alloc_params_t }o--|| trans_meta_t : "id_trans"
    lulc_data_t }o--|| runs_t : "id_run"
    lulc_data_t }o--|| coords_t : "id_coord"
    lulc_data_t }o--|| lulc_meta_t : "id_lulc"
    lulc_data_t }o--|| periods_t : "id_period"
    pred_data_t }o--|| runs_t : "id_run"
    pred_data_t }o--|| periods_t : "id_period"
    pred_data_t }o--|| pred_meta_t : "id_pred"
    pred_data_t }o--|| coords_t : "id_coord"
    runs_t }o--o| runs_t : "parent_id_run"
    trans_demand_t }o--|| runs_t : "id_run"
    trans_demand_t }o--|| periods_t : "id_period"
    trans_demand_t }o--|| trans_meta_t : "id_trans"
    trans_meta_t }o--|| lulc_meta_t : "id_lulc_anterior"
    trans_meta_t }o--|| lulc_meta_t : "id_lulc_posterior"
    trans_models_t }o--|| runs_t : "id_run"
    trans_models_t }o--|| trans_meta_t : "id_trans"
    trans_pot_t }o--|| runs_t : "id_run"
    trans_pot_t }o--|| trans_meta_t : "id_trans"
    trans_pot_t }o--|| periods_t : "id_period_post"
    trans_pot_t }o--|| coords_t : "id_coord"
    trans_preds_t }o--|| runs_t : "id_run"
    trans_preds_t }o--|| pred_meta_t : "id_pred"
    trans_preds_t }o--|| trans_meta_t : "id_trans"
    trans_viability_t }o--|| runs_t : "id_run"
    trans_viability_t }o--|| trans_meta_t : "id_trans"
```
<!-- END GENERATED ER DIAGRAM -->

Throughout this document, a _transition_ takes a coordinate point from its _anterior_ class (the class it had at the start of a period) to its _posterior_ class (the class it has at the end).
Likewise, `id_period_anterior` and `id_period_post` name the periods before and after a transition.

### `coords_t`

<!-- BEGIN GENERATED COLUMNS coords_t: run `Rscript devdocs/er_diagram.R`, do not edit -->
| uniqueness | colname  | type  | description                                    |
| ---------- | -------- | ----- | ---------------------------------------------- |
| \*         | id_coord | int   | Unique ID for each coordinate point            |
|            | lon      | float | Longitude/x coordinate, in the unit of the CRS |
|            | lat      | float | Latitude/y coordinate, in the unit of the CRS  |
<!-- END GENERATED COLUMNS coords_t -->

`coords_t` specifies the coordinate points at which the model is set up and run.
It is either derived from a reference grid (e.g. existing LULC data) or generated from parameters; `as_coords_t()` takes the cells of a raster, such as an empty `terra::rast()` of a given extent and resolution.
Triangular or hexagonal tilings, and a polygon column describing the surface each point stands for, are possible future extensions.

The CRS and grid geometry are stored as table metadata: `epsg`, the bounding box (`xmin`, `xmax`, `ymin`, `ymax`) and `resolution` for regular grids.

Every other spatial table refers to `id_coord` instead of carrying coordinates, so data are stored in long format, one row per coordinate point.
To turn a table with `id_coord`, such as a slice of `lulc_data_t`, back into a raster, `terra::rast(x, coords = db$coords_t)` lays it out on a template built from the grid metadata.

### `periods_t`

<!-- BEGIN GENERATED COLUMNS periods_t: run `Rscript devdocs/er_diagram.R`, do not edit -->
| uniqueness | colname         | type | description                                                                                |
| ---------- | --------------- | ---- | ------------------------------------------------------------------------------------------ |
| alternate  | id_period       | int  | Unique ID for each period                                                                  |
| \*         | start_date      | date | First day of the period                                                                    |
| \*         | end_date        | date | Last day of the period                                                                     |
|            | mean_date       | date | Midpoint of the period, derived from start and end date                                    |
|            | period_length_d | int  | Days between this and the preceding period's midpoints, derived from start and end date    |
|            | is_extrapolated | bool | Whether the period is used for extrapolation (`TRUE`) or matched to observations (`FALSE`) |
<!-- END GENERATED COLUMNS periods_t -->

This table identifies periods in the past and future.
`periods_t()` builds it from a start and end date for the observations, an end date for the extrapolation, and a period length.
Periods do not overlap: each period ends the day before the next one starts.
A date on the boundary between two periods therefore belongs to the later one.

Static predictors (variables that do not change over time) are stored under the special period 0, which starts and ends at the end of the observed range.
They can then be stored and joined like time-varying predictors.

### `runs_t`

<!-- BEGIN GENERATED COLUMNS runs_t: run `Rscript devdocs/er_diagram.R`, do not edit -->
| uniqueness | colname              | type   | description                                                                                                   |
| ---------- | -------------------- | ------ | ------------------------------------------------------------------------------------------------------------- |
| \*         | id_run               | int    | Unique ID for each run; 0 is the base run                                                                     |
|            | parent_id_run        | int    | The run this run inherits data from; `NA` for a root run                                                      |
|            | description          | string | Human-readable description of the run                                                                         |
|            | rng_seed             | int    | Seed for the run's allocation, see `allocate()`; `NA` for none                                                |
|            | id_period_eval_start | int    | First period the run allocates itself, i.e. where it branches off its parent, see `allocate()`; `NA` for none |
<!-- END GENERATED COLUMNS runs_t -->

Runs label data that either overrides base data (e.g. predictors for a scenario) or is produced by a specific experiment (e.g. one allocation in an ensemble).
A run without a parent is a root run; there can be several, and run 0, the base run, is the one every database starts with.
A root run is intended to hold observed LULC data, so `allocate()` stops on one and writes simulated land use to child runs only.
A child run inherits every slice of data it does not override: reading a run-dependent table under a run returns, for each slice, the data of the closest run in its lineage that has it.
For instance, a run that only overrides one predictor reads all other predictors from its parent, and so on up to the base run.
A run's own rows replace the ancestor's whole slice, so store all of its rows, not only the ones that change.
Predictor data is sparse: a point left out of the run's slice of `pred_data_t` gets the predictor's `fill_value`, not the ancestor's value.
Which columns form a slice is declared per table, as the `inherit_by` of its specification: `id_period` for `lulc_data_t`, the pair of `id_period` and `id_pred` for `pred_data_t`, and so on.
Where a predictor has no data for a period, `pred_wide_v()` uses its static period 0, and `pred_data_available_v()` counts it as present.
`$fetch()` does not fall back to period 0, and neither do reads of other tables.
Three kinds of views resolve the lineage in SQL, for every run at once, so that a query only has to filter them by `id_run_origin`, the run that reads:

| View                 | One row per                                                        | Query                     |
| -------------------- | ------------------------------------------------------------------ | ------------------------- |
| `runs_lineage_v`     | run and ancestor, itself included, with the `inheritance_distance` | `inst/runs_lineage_v.sql` |
| `<table>_nearest_v`  | run and slice, with the run that holds the slice as `id_run`       | `inst/nearest_v.sql`      |
| `<table>_resolved_v` | run and row of the table, as the run reads it                      | `inst/resolved_v.sql`     |

For instance, `from lulc_data_resolved_v where id_run_origin = 3 and id_period = 4` is the land use of run 3 in period 4, whichever run it is stored under.
The last two exist for each run-scoped table, with the `_t` of its name replaced.
They are generated from the specifications and stored in the catalog when the tables are created, so SQL written outside the package can use them too, and DuckDB plans them as part of the query that reads them.
`$get_read_expr(table_name, id_run)`, and with it `$fetch(table_name, id_run = )`, reads a run without ancestors from the table directly and every other run from the view.
A query that counts or joins stored rows for many runs should read `<table>_nearest_v` and scan the table once per stored slice instead, as `inst/lulc_area.sql` does.

The resolution is computed on each read rather than stored.
For the tables that are too large to be scanned for their slices on each read (`lulc_data_t`, `pred_data_t` and `trans_pot_t`, those with `index_slices` in their specification), an index lists the slices each run holds: `lulc_data_slices_t` has a row per `id_run` and `id_period`.
`$commit()` and `$delete_from()` write it in the transaction that writes the data.
Its rows only state what a run holds itself.
Storing what a run _inherits_ would be wrong as soon as one process registers a child run while another writes to the parent: neither sees the other's rows, and both commits succeed.
It would hardly be faster either: with 81 runs and 426 million rows of land use, reading one period takes 0.1 s through the view and 0.07 s with a stored resolution, against 0.3 s if the slices are scanned from the data.
New slices are inserted rather than merged, because concurrent inserts into one table do not conflict in DuckLake while updates do; two processes writing the same slice can thus leave two equal rows.
DuckLake has neither triggers nor constraints, so SQL that writes to these tables without the package has to write the index as well; `stale_slices_v()` finds slices where it did not.

Users add columns to `runs_t` to document how a run was made (allocator, model selection, anything else); the package does not record these itself.
`rng_seed` and `id_period_eval_start`, `NA` where unset and not inherited, are read by `allocate()`.
Given several runs, `allocate()` goes period by period, each for every run that has reached its `id_period_eval_start`, so that a branch finds the land use of the run it branches off.
At its branching period, a run uses its parent's potentials unless it holds inputs of its own (predictors, the anterior land use, models, potentials or `trans_viability_t` overrides), and shares its parent's allocation context if it also holds no rates or allocation parameters of its own.

### `lulc_meta_t` + `lulc_data_t`

`lulc_meta_t` describes each land use / land cover class.

<!-- BEGIN GENERATED COLUMNS lulc_meta_t: run `Rscript devdocs/er_diagram.R`, do not edit -->
| uniqueness | colname     | type   | description                                                      |
| ---------- | ----------- | ------ | ---------------------------------------------------------------- |
| alternate  | id_lulc     | int    | Unique ID for each land use class                                |
| \*         | name        | string | Concise name for use in code and queries, e.g. `forest_dense`    |
|            | pretty_name | string | Long name for plots and output, e.g. _Dense/Old Growth Forest_   |
|            | description | string | Long description / operationalization                            |
|            | src_classes | list   | List of the source class IDs that are aggregated into this class |
<!-- END GENERATED COLUMNS lulc_meta_t -->

The `src_classes` column allows aggregating from source data class IDs to the harmonized LULC classes used in the model.

`lulc_data_t` records that at a given place and time, a certain class was observed or allocated.
Every coordinate point of `coords_t` must have a class in every observed period.

<!-- BEGIN GENERATED COLUMNS lulc_data_t: run `Rscript devdocs/er_diagram.R`, do not edit -->
| uniqueness | colname   | type | description                  |
| ---------- | --------- | ---- | ---------------------------- |
| \*         | id_run    | int  | Foreign key to `runs_t`      |
| \*         | id_coord  | int  | Foreign key to `coords_t`    |
|            | id_lulc   | int  | Foreign key to `lulc_meta_t` |
| \*         | id_period | int  | Foreign key to `periods_t`   |
<!-- END GENERATED COLUMNS lulc_data_t -->

The table is partitioned by `id_run`.

Some observational datasets, e.g. the Swiss [_Surface Statistics_](https://www.bfs.admin.ch/bfs/de/home/statistiken/raum-umwelt/nomenklaturen/arealstatistik.html), have exact dates for individual observations.
If they matter, add them as predictors, e.g. "number of years before or after the period's mean date".

### `pred_meta_t` + `pred_data_t`

`pred_meta_t` describes each predictor.

<!-- BEGIN GENERATED COLUMNS pred_meta_t: run `Rscript devdocs/er_diagram.R`, do not edit -->
| uniqueness | colname           | type   | description                                                                                                                                                  |
| ---------- | ----------------- | ------ | ------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| alternate  | id_pred           | int    | Unique ID for each predictor                                                                                                                                 |
| \*         | name              | string | Concise name for use in code and queries, e.g. `distance_road`                                                                                               |
|            | pretty_name       | string | Name for plots and output, e.g. _Distance To Closest Road_                                                                                                   |
|            | description       | string | Long description / operationalization                                                                                                                        |
|            | orig_format       | string | Original format, e.g. "100m raster, daily"                                                                                                                   |
|            | sources           | list   | Where the data were fetched: list column of data.frames with columns `url` and `md5sum`                                                                      |
|            | unit              | string | SI units for physical properties, or more complex descriptors like "bed nights/year" as a proxy for touristic activity; `NA` for categorical values          |
|            | factor_levels     | list   | List of character vectors, the ordered level labels when `data_type` is "factor" or "ordered"                                                                |
|            | data_type         | factor | Factor with levels "int", "float", "bool", "factor", "ordered": the type the stored values are cast back to                                                  |
|            | fill_value        | string | Value of the `coords_t` coordinate points that are not explicitly stored in `pred_data_t`                                                                    |
|            | neighbor_relation | map    | For neighbor predictors: the class counted, `id_lulc`, and the bounds of the distance interval, `distance_min` and `distance_max`; see `neighbor_predictors` |
<!-- END GENERATED COLUMNS pred_meta_t -->

`pred_data_t` stores the predictor values.
All predictor types share one `value` column stored as float; `data_type` and `factor_levels` cast them back when read.

<!-- BEGIN GENERATED COLUMNS pred_data_t: run `Rscript devdocs/er_diagram.R`, do not edit -->
| uniqueness | colname   | type  | description                                                           |
| ---------- | --------- | ----- | --------------------------------------------------------------------- |
| \*         | id_run    | int   | Foreign key to `runs_t`                                               |
| \*         | id_period | int   | Foreign key to `periods_t`                                            |
| \*         | id_pred   | int   | Foreign key to `pred_meta_t`                                          |
| \*         | id_coord  | int   | Foreign key to `coords_t`                                             |
|            | value     | float | Predictor value, stored as double and cast back through `pred_meta_t` |
<!-- END GENERATED COLUMNS pred_data_t -->

Unlike `lulc_data_t`, `pred_data_t` need not hold a row for every coordinate point.
Neighbor predictors, those with a `neighbor_relation`, have no rows at all: they are counted in the LULC data of the anterior period wherever they are used, see [Neighbor predictors](#neighbor-predictors).
Values may be stored only where they are informative; `pred_wide_v()` gives the remaining points the predictor's `fill_value`.
A population predictor, for instance, only needs rows where the population is greater than 0, with a `fill_value` of 0.

The table is partitioned by `(id_run, id_period)`.

### `trans_meta_t`

Relates _anterior_ and _posterior_ classes to each other as _transitions_, with statistics about their frequency in the observed data.
`derive_trans_meta_t(db)` derives it from the transitions in the observed periods of `trans_v(db)`.
The table is the same for every run: `id_trans` identifies a pair of classes everywhere it is referenced.

<!-- BEGIN GENERATED COLUMNS trans_meta_t: run `Rscript devdocs/er_diagram.R`, do not edit -->
| uniqueness | colname           | type  | description                                                                 |
| ---------- | ----------------- | ----- | --------------------------------------------------------------------------- |
| alternate  | id_trans          | int   | Unique ID for each transition                                               |
| \*         | id_lulc_anterior  | int   | Foreign key to `lulc_meta_t`, the class before the transition               |
| \*         | id_lulc_posterior | int   | Foreign key to `lulc_meta_t`, the class after the transition                |
|            | cardinality       | int   | How many times this transition was observed                                 |
|            | frequency_rel     | float | Frequency relative to all observed transitions                              |
|            | frequency_abs     | float | Frequency relative to all pairs of consecutive observations, changed or not |
<!-- END GENERATED COLUMNS trans_meta_t -->

### `trans_viability_t`

<!-- BEGIN GENERATED COLUMNS trans_viability_t: run `Rscript devdocs/er_diagram.R`, do not edit -->
| uniqueness | colname   | type | description                                                                                 |
| ---------- | --------- | ---- | ------------------------------------------------------------------------------------------- |
| \*         | id_run    | int  | Foreign key to `runs_t`                                                                     |
| \*         | id_trans  | int  | Foreign key to `trans_meta_t`                                                               |
|            | is_viable | bool | Whether the transition is viable for modeling in this run (and the runs inheriting from it) |
<!-- END GENERATED COLUMNS trans_viability_t -->

Viability for transition potential modeling.
A transition can be non-viable for conceptual or statistical reasons.
A model may contain an "other" class that simplifies what a class can turn into; since "other" says nothing about what comes next, transitions out of it cannot be modeled (`exclude_anterior`).
And a transition may be observed too rarely for statistical inference (`min_cardinality_abs`, `min_frequency_rel`).
Including or excluding a transition is relevant for the path along which a certain land use share may be reached: if class `a->c` is not a directly permissible transition, it matters whether we can fill `c` only via `a->b1->c` or also via `a->b2->c`.


### `trans_preds_t`

An m to n relation listing the predictors each transition's model may use, aka the feature selection.
`derive_trans_preds_t()` without a filter returns the cartesian product of predictors and viable transitions marked as selected.
When calling `derive_trans_preds_t()` with a `filter` argument (see [mlr3filters](https://mlr3filters.mlr-org.com)), each previously selected predictor is scored.
The caller can then determine an elimination threshold based on the obtained filter scores, setting `is_selected=FALSE` for predictors below the cutoff.
By repeating this scoring/elimination step, different filters can be applied in series to prunes the selection step by step, e.g. a cheap correlation filter first and an importance-based one on what remains.
By making the selection an explicit field instead of simply dropping the `id_trans x id_pred` relation from the table, we i) handle run inheritance cleanly, and ii) retain the filter scores for later reporting purposes.


<!-- BEGIN GENERATED COLUMNS trans_preds_t: run `Rscript devdocs/er_diagram.R`, do not edit -->
| uniqueness | colname     | type | description                                            |
| ---------- | ----------- | ---- | ------------------------------------------------------ |
| \*         | id_run      | int  | Foreign key to `runs_t`                                |
| \*         | id_pred     | int  | Foreign key to `pred_meta_t`                           |
| \*         | id_trans    | int  | Foreign key to `trans_meta_t`                          |
|            | is_selected | bool | Whether the models of the transition use the predictor |
<!-- END GENERATED COLUMNS trans_preds_t -->

### `trans_demand_t`

The change a run demands, per period and transition.
It is stored as a rate, the share of the anterior class's cells that `allocate()` is asked to change in the period, and not as a probability.
The rows of observed periods hold the observed rates, which a hindcast is asked to reproduce.
A rate of 0 demands that the transition does not happen.
Without a row, a transition takes the rate of the closest ancestor that has one, and does not happen if there is none.

<!-- BEGIN GENERATED COLUMNS trans_demand_t: run `Rscript devdocs/er_diagram.R`, do not edit -->
| uniqueness | colname   | type  | description                                                                                                                       |
| ---------- | --------- | ----- | --------------------------------------------------------------------------------------------------------------------------------- |
| \*         | id_run    | int   | Foreign key to `runs_t`                                                                                                           |
| \*         | id_period | int   | Foreign key to `periods_t`                                                                                                        |
| \*         | id_trans  | int   | Foreign key to `trans_meta_t`                                                                                                     |
|            | rate      | float | Transition rate: count of transitions in (id_trans, id_period) over number of cells of id_lulc_anterior at the start of id_period |
<!-- END GENERATED COLUMNS trans_demand_t -->

`derive_trans_demand_t()` returns the observed rates of a run, with a 0 for a transition that did not happen and no row where its anterior class had no cells.
With `method = "trend"` it adds rates for the extrapolated periods from a linear regression on the logit of the observed ones, rescaled for the length of the periods, and with `method = "targets"` from a linear program that takes target class shares or areas and yields a constrained optimal set of rates (see `trans_rate_lp`).

### `trans_models_t`

Transition potential models: for each viable `id_trans`, one or more fitted models with their scores.
The table is populated in one of two ways:

- Select by score: each call to `fit_partial_models(db, learner, ...)` fits one candidate learner per transition on a training split and scores it on the held-out split; `fit_full_models(db, select_score = ...)` refits the best-scoring candidate per transition on the full data.
  The held-out rows are drawn at random, from given anterior periods, or as spatial blocks (`holdout`).
- Direct: `fit_full_models(db, learner = ...)` fits the given learner on the full data straight away, with no candidates to compare; given a `holdout`, it scores the learner on it first. An mlr3 `AutoTuner` works in either mode and does its own tuning internally.

`max_train_rows` trains each learner on a case-control sample of its training rows, never of the held-out rows, weighted so that the predicted probabilities keep the level of a fit on every row.

<!-- BEGIN GENERATED COLUMNS trans_models_t: run `Rscript devdocs/er_diagram.R`, do not edit -->
| uniqueness | colname              | type   | description                                                                                                                                                                                                                                                                                                                                                                                    |
| ---------- | -------------------- | ------ | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| \*         | id_run               | int    | Foreign key to `runs_t`                                                                                                                                                                                                                                                                                                                                                                        |
| \*         | id_trans             | int    | Foreign key to `trans_meta_t`                                                                                                                                                                                                                                                                                                                                                                  |
| \*         | learner_id           | string | mlr3 twoclass `LearnerClassif`(https://mlr3.mlr-org.com/reference/LearnerClassif.html) key, e.g. `"classif.ranger"`                                                                                                                                                                                                                                                                            |
|            | learner_params       | map    | MAP of atomic scalar learner hyperparameters for querying; complete hyperparameters are captured by `learner_spec`. A model trained on a sample of its rows also holds `max_train_rows` and, if seeded, `train_seed`, see `fit_full_models()`. A fit that failed is recorded as a sentinel row whose `learner_params` holds a single `error_message` entry, and whose `learner_full` is `NULL` |
|            | learner_spec         | list   | BLOB of serialized untrained mlr3 `Learner`; for AutoTuners, this is the optimal inner learner after tuning                                                                                                                                                                                                                                                                                    |
|            | crossval_score       | map    | MAP of cross-validation performance scores (from `prediction$score(measures)`)                                                                                                                                                                                                                                                                                                                 |
|            | crossval_predictions | list   | BLOB of serialized mlr3 `PredictionClassif` on the held-out test split                                                                                                                                                                                                                                                                                                                         |
|            | learner_full         | list   | BLOB of serialized trained mlr3 `Learner` fitted on the full dataset, used for extrapolation                                                                                                                                                                                                                                                                                                   |
<!-- END GENERATED COLUMNS trans_models_t -->

The table is partitioned by `id_run`.

The blob columns are the only part of the database that depends on R: they hold mlr3 objects serialized with `qs2`, which only R can read.
Every other table is plain data that any DuckLake client can read and write.

Each model is currently a two-class model of a single transition, so the potentials of a cell's transitions are not constrained to sum to 1.
Multiclass learners (ethzplus/evoland.plus#58) would fit one model per anterior class; the table, keyed by `id_trans`, has no place for them yet.

### `alloc_params_t`

<!-- BEGIN GENERATED COLUMNS alloc_params_t: run `Rscript devdocs/er_diagram.R`, do not edit -->
| uniqueness | colname             | type  | description                                                                                                                                                                                       |
| ---------- | ------------------- | ----- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| \*         | id_run              | int   | Foreign key to `runs_t`                                                                                                                                                                           |
| \*         | id_trans            | int   | Foreign key to `trans_meta_t`                                                                                                                                                                     |
|            | mean_patch_size     | float | Mean area of new patches (in cell units); a patch is a set of cells connected by their edges (rook adjacency)                                                                                     |
|            | patch_size_variance | float | Variance of patch area (in cell units)                                                                                                                                                            |
|            | patch_elongation    | float | Mean patch elongation, `1 - sqrt(lambda_2 / lambda_1)` from the eigenvalues of the patch's covariance, from 0 (isometric) to 1 (linear); the raw shape summary from `calculate_class_stats_cpp()` |
|            | frac_expander       | float | Fraction of transition cells that touch a patch of the posterior class from before the transition, by an edge or a corner, in [0, 1]; the others form new patches                                 |
<!-- END GENERATED COLUMNS alloc_params_t -->

Patch statistics measured on the observed transitions, used to parameterize allocation.
`derive_alloc_params_t()` estimates one set per viable transition for the run `id_run`; perturbed variants for sensitivity analysis go on child runs.

The CLUMPY and Dinamica allocators read `mean_patch_size`, `patch_size_variance` and `patch_elongation`, which the Dinamica allocator converts to Dinamica's isometry parameter.
Only the Dinamica allocator reads `frac_expander`; whether CLUMPY should split allocation into expansion and new patches too is open in ethzplus/evoland.plus#78.

### Neighbor predictors

A neighbor predictor counts, around each coordinate point, the points of one class within a distance interval, in the LULC data of the anterior period.
It has no table of its own: it is a row of `pred_meta_t` whose `neighbor_relation` holds the class (`id_lulc`) and the bounds of the interval (`distance_min`, `distance_max`), registered by `add_predictor_neighbors()`.
A point at euclidean distance `d` counts if `distance_min < d <= distance_max`, so distinct points with the same coordinates are never counted, just as a point is not its own neighbor.

The counts are not stored but computed in C++ (`neighbor_counts_cpp()`) whenever a design matrix for training or prediction is built, so that they follow the LULC data of every period a run allocates; `neighbor_counts_v()` exports them.
The points are sorted into a grid of cells a quarter of the largest distance wide, and each origin scans the cells within reach, so the cost is proportional to the number of point pairs within that distance, and the points need not form a regular grid.
Storing the pairs would take one row per pair, about 1.1 GB for 4 million points within 1000 m on a 100 m grid, and minutes to build, without making the counts faster to read.
Stored counts per run and period in `pred_data_t` would take about ten times the space of the LULC data they are counted from, at a radius of ten cells.

Directional neighborhood predictors (ethzplus/evoland.plus#77) would add a bearing interval to `neighbor_relation`, and a test of each pair's bearing to the count.

### `trans_pot_t`

The raw transition potential per coordinate point, transition and posterior period: the probability the transition's model predicts, in [0, 1].
Raw potentials are not calibrated to the demanded rates, and the potentials of a cell's transitions may sum to more than 1.
The `trans_pot_v` view makes them allocation-ready (see [Views](#views)).

The table is written by `predict_trans_pot()`.
It carries `id_run` so that each run can use its own potentials; with `allocate_one_period(..., potentials_ancestor = 1)`, sibling runs (e.g. a Monte Carlo ensemble) share the potentials predicted under their parent run.
Potentials can also be computed outside the package and written to the table directly.
It is partitioned by `id_run`.

<!-- BEGIN GENERATED COLUMNS trans_pot_t: run `Rscript devdocs/er_diagram.R`, do not edit -->
| uniqueness | colname        | type  | description                                                                |
| ---------- | -------------- | ----- | -------------------------------------------------------------------------- |
| \*         | id_run         | int   | Foreign key to `runs_t`                                                    |
| \*         | id_trans       | int   | Foreign key to `trans_meta_t`                                              |
| \*         | id_period_post | int   | Foreign key to `periods_t`, the posterior period                           |
| \*         | id_coord       | int   | Foreign key to `coords_t`                                                  |
|            | value          | float | Raw transition potential in [0, 1], as predicted by the transition's model |
<!-- END GENERATED COLUMNS trans_pot_t -->

## Views

Views are computed on demand and not stored.
The views below are read from R; those that resolve the run lineage are part of the catalog, see [`runs_t`](#runs_t).
A view without parameters is an active binding of `evoland_db` (`db$lulc_meta_long_v`); a view with parameters is a function taking the database first (`trans_v(db, id_run)`).
These functions read each run through its lineage, except in two cases:

- `brier_score_v()`, `toc_auc_v()` and `change_frequency_v()` read only the reference run through its lineage, and the members of an ensemble from their own rows.
- `trans_models_v()`, `crossval_scores_v()` and `crossval_predictions_v()` return the models as stored, each under the run it was fitted for.

| View                                            | Returns                                                                                                                                                                     |
| ----------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `trans_v(db)`                                   | Land use transitions: one row per coordinate point and period, with the class in the preceding period as anterior. Input to `derive_trans_meta_t()` and the observed rates. |
| `lulc_meta_long_v`                              | `lulc_meta_t` unrolled to one row per source class, for reclassifying source data.                                                                                          |
| `pred_sources_v`                                | Distinct predictor source URLs and their MD5 checksums.                                                                                                                     |
| `pred_data_available_v(db)`                     | Per run, predictor and period, whether predictor data is present, to check that it is complete.                                                                             |
| `pred_wide_v(db, id_period_anterior, id_trans)` | Predictors in wide format, for fitting and prediction: per point of a transition's anterior class and anterior period, its class in the next period besides the predictors. |
| `neighbor_counts_v(db, id_period)`              | The counts of the neighbor predictors in the shape of `pred_data_t`, for export.                                                                                            |
| `trans_meta_v(db)`                              | `trans_meta_t` with `is_viable` resolved for a run.                                                                                                                         |
| `trans_models_v(db)`                            | `trans_models_t` with its mlr3 objects deserialized.                                                                                                                        |
| `crossval_scores_v(db)`                         | Cross-validation scores, one row per run, transition, learner and measure.                                                                                                  |
| `crossval_predictions_v(db)`                    | Predictions of the cross-validated models on their held-out rows.                                                                                                           |
| `trans_pot_v(db, id_period_post)`               | Allocation-ready potentials: each transition's raw potentials scaled so their mean matches the demanded rate, then divided by the cell's total wherever that exceeds 1.     |
| `trans_rates_v(db)`                             | Demanded transition rates and those realized in the land use, per run and period.                                                                                           |
| `lulc_area_v(db)`                               | Number of cells of each land use class and its share of all cells, per run and period.                                                                                      |
| `lulc_crosstab_v(db, ...)`                      | Cross-tabulation of land use between two periods, of one run or of two.                                                                                                     |
| `figure_of_merit_v(db, ...)`                    | Pontius' figure of merit of simulated against observed change, per run and optionally per transition.                                                                       |
| `lulc_agreement_v(db, ...)`                     | Quantity and allocation disagreement and Kappa Simulation of simulated against observed land use, per run.                                                                  |
| `brier_score_v(db, ...)`                        | Brier score of ensembles of simulated land use, and its skill against random allocation.                                                                                    |
| `toc_auc_v(db, ...)`                            | How well ensembles rank the cells by where change was observed, as the AUC.                                                                                                 |
| `change_frequency_v(db, ...)`                   | Per cell, the share of an ensemble's runs that changed its land use.                                                                                                        |
| `trans_similarity_v(db, ...)`                   | Fuzzy similarity of simulated and observed change, per run and transition.                                                                                                  |
| `stale_slices_v(db)`                            | Slices whose index disagrees with the data, after writes that bypassed the package.                                                                                         |
| `coords_minimal`, `extent`                      | `coords_t` reduced to `id_coord`, `lon`, `lat` with grid metadata, and its extent as a `terra::SpatExtent`.                                                                 |

Views longer than a few lines live as SQL in `inst/*.sql`; see [../style/sql.md](../style/sql.md).
