#' @title `evoland_db` - R6 Class for lulc data management
#'
#' @description
#' An R6 class that provides an interface to a folder-based data storage system
#' for the evoland.plus package. This class uses DuckDB for in-memory SQL operations
#' while persisting data to a DuckLake catalog on disk.
#'
#' Inherits from [ducklake_db] for generic database operations.
#'
#' @seealso
#' Additional methods and active bindings are added to this class in separate files:
#'
#' - [evoland_db_views] - View active bindings (lulc_meta_long_v, etc.) and methods
#'
#' @include ducklake_db.R ducklake_db_utils.R alloc_params_t.R coords_t.R lulc_data_t.R
#' @include lulc_meta_t.R neighbors_t.R periods_t.R pred_data_t.R pred_meta_t.R reporting_t.R
#' @include runs_t.R trans_meta_t.R trans_models_t.R trans_pot_t.R trans_preds_t.R
#' @include trans_rates_t.R trans_viability_t.R
#' @export

evoland_db <- R6::R6Class(
  classname = "evoland_db",
  inherit = ducklake_db,

  ## Public Methods ----
  public = list(
    #' @description
    #' Initialize a new evoland_db object
    #' @param path Character. Path to the data folder; may be omitted
    #' when both `catalog` and `data_path` are given, see [ducklake_db].
    #' @param read_only Logical. Whether to update the reporting table upon
    #' initialization; if TRUE, the catalog is attached read-only.
    #' @param catalog Character. DuckLake catalog connection, see [ducklake_db].
    #' @param data_path Character. DuckLake data files location, see [ducklake_db].
    #' @param sqlite_journal_mode Character. Journal mode for a SQLite catalog, see [ducklake_db].
    #' @param expire_older_than,delete_older_than Retention for `$checkpoint()`, see [ducklake_db].
    #' @param binding_timeout Seconds a read through a table binding may take, see [ducklake_db].
    #' @param ... passed on to `set_report`
    #'
    #' @return A new `evoland_db` object
    initialize = function(
      path = NULL,
      read_only = FALSE,
      catalog = NULL,
      data_path = NULL,
      sqlite_journal_mode = "wal",
      expire_older_than = NULL,
      delete_older_than = NULL,
      binding_timeout = 2,
      ...
    ) {
      super$initialize(
        path = path,
        read_only = read_only,
        catalog = catalog,
        data_path = data_path,
        sqlite_journal_mode = sqlite_journal_mode,
        expire_older_than = expire_older_than,
        delete_older_than = delete_older_than,
        binding_timeout = binding_timeout
      )
      if (!read_only) {
        # one transaction, so that opening a database either bootstraps both
        # tables or neither -- and costs one snapshot rather than two
        self$transaction({
          self$set_report(...)
          # only when missing: upserting the base run would reset its rng_seed and
          # id_period_eval_start each time the database is opened
          if (self$row_count("runs_t", where = "id_run = 0") == 0L) {
            self$commit(as_runs_t(), "runs_t", method = "upsert")
          }
        })
      }
      invisible(self)
    },

    #' @description
    #' Get SQL expression to read a table, respecting the run hierarchy. For each
    #' data slice, returns data from the closest ancestor run that has it.
    #' @param table_name Character string table name
    #' @param id_run Integer, the run whose lineage is read. `NULL` (default) reads the rows
    #' of every run as stored, which is what the table bindings and `$fetch()` return.
    #' @return Character string SQL expression (a composable subquery)
    get_read_expr = function(table_name, id_run = NULL) {
      get_evoland_db_read_expr(self, super, table_name, id_run)
    },

    #' @description Print method for evoland_db
    #' @param ... passed to super$print
    print = function(...) {
      super$print()
    },

    ### Setter methods ----
    #' @description Set reporting metadata, see [db_set_report()]
    #' @param ... each named argument is entered into the table with the argument name
    #' as its key
    set_report = function(...) {
      create_method_binding(db_set_report)
    },

    #' @description Set the neighbors table, see [set_neighbors()]
    #' @param max_distance Maximum distance
    #' @param distance_breaks Numeric vector of distance breaks
    #' @param overwrite Logical, whether to overwrite existing neighbors_t table
    #' @param quiet Logical, whether to suppress messages about progress
    #' @param chunksize Integer, chunksize for writing; keeps down memory pressure
    set_neighbors = function(
      max_distance = 1000,
      distance_breaks = c(0, 100, 500, 1000),
      overwrite = FALSE,
      quiet = FALSE,
      chunksize = 1e7
    ) {
      create_method_binding(set_neighbors)
    },

    #' @description Generate neighbor prediction table, i.e. "how many neighbors within
    #' distance X are of type Y", see [generate_neighbor_predictors()]
    #' @param id_run Run whose map is counted and under which the predictors are written
    generate_neighbor_predictors = function(id_run = 0L) {
      create_method_binding(generate_neighbor_predictors)
    },

    #' @description Append new neighbors to predictor for a given period; depends on
    #' generate_neighbor_predictors() having been run.
    #' @param id_period Period to calculate predictors for
    #' @param id_run Run whose map is counted and under which the predictors are written
    upsert_new_neighbors = function(id_period, id_run = 0L) {
      create_method_binding(upsert_new_neighbors)
    },

    #' @description Add a predictor, see [add_predictor()]
    #' @param pred_data_raw Data frame with columns `id_coord`, `id_period`, and `value`
    #' @param name Unique short name
    #' @param fill_value Value to substitute if a coordinate point in [coords_t] does
    #' not have an explicit associated value
    #' @param pretty_name char, Friendly name for use in reporting
    #' @param description char, For use in reporting.
    #' @param orig_format char, Format description of the underlying data (raster, vector…)
    #' @param sources data.frame with url/md5sum columns, used for keeping track of
    #' underlying raw data, see [download_and_verify()]
    #' @param unit char, SI unit for physical predictors, or descriptions like
    #' "bed nights/year" as a proxy for touristic activity
    #' @param id_run Integer; the run the predictor data are written under
    add_predictor = function(
      pred_data_raw,
      name,
      fill_value,
      pretty_name = name,
      description = NA_character_,
      orig_format = NA_character_,
      sources = list(),
      unit = NA_character_,
      id_run = 0L
    ) {
      create_method_binding(add_predictor, with_private = TRUE)
    },

    #' @description Get transitions along with their predictor data in a wide
    #' data.table, see [pred_wide_train_v()]
    #' @param id_trans Integer transition ID, see [trans_meta_t]
    #' @param id_pred Optional integer vector of predictor IDs to include
    #' @param id_period_anterior Optional integer vector of anterior periods to train on;
    #'   `NULL` (default) uses every observed anterior period
    #' @param id_run Integer, the run whose land use and predictors are read
    pred_wide_train_v = function(
      id_trans,
      id_pred,
      id_period_anterior = NULL,
      id_run = 0L
    ) {
      create_method_binding(pred_wide_train_v)
    },

    #' @description Retrieve a wide view of the predictor data, see [pred_wide_predict_v()]
    #' @param id_trans Integer transition ID, see [trans_meta_t]
    #' @param id_period_anterior Integer ID of period to retrieve data for
    #' @param id_run Integer, the run whose predictors and anterior map are read
    pred_wide_predict_v = function(id_trans, id_period_anterior, id_run = 0L) {
      create_method_binding(pred_wide_predict_v)
    },

    #' @description The transition metadata with `is_viable` resolved for a run, see
    #' [trans_meta_v()] and [trans_viability_t]
    #' @param id_run Integer, the run whose viability overrides are read, through its lineage
    trans_meta_v = function(id_run = 0L) {
      create_method_binding(trans_meta_v)
    },

    ### Validation methods ---
    #' @description Pontius' figure of merit of simulated against observed change, see
    #' [figure_of_merit_v()]
    #' @param id_period_anterior Integer, period of the initial map
    #' @param id_period_post Integer, period of the observed and simulated maps
    #' @param id_run_reference Integer, run holding the initial and observed maps
    #' @param id_run_simulated Integer vector, runs holding the simulated maps; defaults to
    #' the root run, 0
    #' @param by_transition Logical; if `TRUE`, report per transition instead of overall.
    #' @param exclude_id_lulc Integer vector of classes; cells whose class in the reference
    #' run, at `id_period_anterior` or `id_period_post`, is one of them are ignored. Default
    #' none.
    figure_of_merit_v = function(
      id_period_anterior,
      id_period_post,
      id_run_reference,
      id_run_simulated = 0L,
      by_transition = FALSE,
      exclude_id_lulc = integer(0)
    ) {
      create_method_binding(figure_of_merit_v)
    },

    #' @description Ensembles of simulated maps scored as probabilistic forecasts of the
    #' observed map, see [brier_score_v()]
    #' @param id_period_anterior Integer, period of the initial map
    #' @param id_period_post Integer, period of the observed and simulated maps
    #' @param id_run_reference Integer, run holding the initial and observed maps
    #' @param ensembles Named list of integer vectors, the runs of each ensemble, each holding
    #' a map of its own for `id_period_post`; or an integer vector for a single ensemble
    #' @param by_anterior Logical; if `TRUE`, report per anterior class instead of overall.
    #' @param changeable_only Logical; if `TRUE` (default), score only the cells whose
    #' anterior class has a viable transition.
    #' @param exclude_id_lulc Integer vector of classes to ignore, see [brier_score_v()].
    brier_score_v = function(
      id_period_anterior,
      id_period_post,
      id_run_reference,
      ensembles,
      by_anterior = FALSE,
      changeable_only = TRUE,
      exclude_id_lulc = integer(0)
    ) {
      create_method_binding(brier_score_v)
    },

    #' @description Cross-tabulation of land use between two periods, see [lulc_crosstab_v()]
    #' @param id_period_anterior,id_period_post Integer, the two periods to compare
    #' @param id_run_anterior Integer, run to read `id_period_anterior` from; defaults to the
    #' root run, 0
    #' @param id_run_post Integer, run to read `id_period_post` from; defaults to
    #' `id_run_anterior`
    lulc_crosstab_v = function(
      id_period_anterior,
      id_period_post,
      id_run_anterior = 0L,
      id_run_post = id_run_anterior
    ) {
      create_method_binding(lulc_crosstab_v)
    },

    ### Allocation methods ---
    #' @description
    #' Estimates allocation parameters for all viable transitions, see
    #' [create_alloc_params_t()]
    #' @param id_period_post Optional integer vector; estimate only from the period pairs
    #'   ending in these periods. `NULL` (default) uses every observed pair.
    #' @param id_run Integer; the run whose land use is read and whose `id_run` the
    #'   parameters carry
    create_alloc_params_t = function(id_period_post = NULL, id_run = 0L) {
      create_method_binding(create_alloc_params_t)
    },

    #' @description Retrieve LULC data as a SpatRaster object for a given
    #' period. See [lulc_data_as_rast()]
    #' @param id_period Optional integer vector of period IDs to include. If
    #'   NULL (default), all periods are included.
    #' @param id_run Integer; the run whose land use is read
    lulc_data_as_rast = function(id_period = NULL, id_run = 0L) {
      create_method_binding(lulc_data_as_rast)
    },

    #' @description
    #' Fit full models (trained on the complete dataset) for each viable transition,
    #' see [fit_full_models()]. Two mutually exclusive modes: pass `learner` to train
    #' directly, or pass `select_score` to pick the best partial model by score.
    #' @param learner An mlr3 `Learner` or `AutoTuner` for direct-learner mode (`NULL`
    #'   when `select_score` is used).
    #' @param select_score Measure ID string for score-select mode, e.g. `"classif.auc"`
    #'   (`NULL` when `learner` is used).
    #' @param select_maximize Logical; maximize (`TRUE`) or minimize (`FALSE`) the score.
    #' @param max_train_rows Optional integer; train each model on a weighted case-control
    #'   sample of at most this many rows. `NULL` (default) trains on every row.
    #' @param seed Optional integer seed for the sample and the learner
    #' @param compute Name of the mirai compute profile to run on, see [map_evoland()]
    #' @param id_trans Optional integer vector; fit only these transitions.
    #' @param id_period_anterior Optional integer vector; train only on transitions
    #'   observed from these anterior periods. `NULL` (default) uses all observed periods.
    #' @param id_run Integer; the run to fit for. Its predictor selection is read through its
    #'   lineage, and the models are labelled with it.
    fit_full_models = function(
      learner = NULL,
      select_score = NULL,
      select_maximize = TRUE,
      max_train_rows = NULL,
      seed = NULL,
      compute = "default",
      id_trans = NULL,
      id_period_anterior = NULL,
      id_run = 0L
    ) {
      create_method_binding(fit_full_models)
    },

    #' @description Fit partial models for each viable transition. Models are trained on a
    #' subsample and evaluated on the held-out data, see
    #' [fit_partial_models()] for details.
    #' @param learner An mlr3 `Learner` or `AutoTuner` R6 object.
    #' @param measures A vector of `Measure` names passed to [mlr3::msr] or a list of
    #' `Measure` objects for scoring the held-out split.
    #' @param sample_frac Fraction in \(0, 1\) of the rows, or blocks, to train on.
    #' @param holdout Character, how the held-out rows are chosen: `"random"` (default),
    #'   `"temporal"` (the latest anterior period) or `"spatial"` (blocks of `block_size`).
    #' @param block_size Numeric, the side of the blocks of a spatial holdout, in the unit
    #'   of the CRS.
    #' @param seed Random seed for reproducible sampling
    #' @param compute Name of the mirai compute profile to run on, see [map_evoland()]
    #' @param id_trans Optional integer vector; fit only these transitions.
    #' @param id_period_anterior Optional integer vector; train and score only on
    #'   transitions observed from these anterior periods. `NULL` (default) uses all
    #'   observed periods.
    #' @param id_run Integer; the run to fit for. Its predictor selection is read through its
    #'   lineage, and the models are labelled with it.
    fit_partial_models = function(
      learner,
      measures,
      sample_frac = 0.7,
      holdout = c("random", "temporal", "spatial"),
      block_size = NULL,
      seed = NULL,
      compute = "default",
      id_trans = NULL,
      id_period_anterior = NULL,
      id_run = 0L
    ) {
      create_method_binding(fit_partial_models)
    },

    #' @description
    #' Get cross-validation plots for stored predictions, see [get_crossval_plots()]
    #' @param id_run Optional integer; filter by run ID.
    #' @param id_trans Optional integer; filter by transition ID.
    #' @param ... Passed to [mlr3viz::autoplot.PredictionClassif()]
    get_crossval_plots = function(id_run = NULL, id_trans = NULL, ...) {
      create_method_binding(get_crossval_plots)
    },

    #' @description
    #' Set an initial full set of transition / predictor relations for a run, see
    #' [set_full_trans_preds()]
    #' @param reset Logical, start the run's selection over, removing its rows and their
    #' scores? Default FALSE.
    #' @param id_run Integer; the run to write the predictor sets for
    set_full_trans_preds = function(reset = FALSE, id_run = 0L) {
      create_method_binding(set_full_trans_preds)
    },

    #' @description Add filter scores to predictors for each `id_run, id_trans`.
    #' See [get_pred_filter_score()].
    #' @param filter Character passed to [mlr3filters::flt] or
    #' [mlr3filters::Filter] object specifying the filter method to use for
    #' feature selection.
    #' @param id_trans Optional integer vector; score only these transitions.
    #' @param compute Name of the mirai compute profile to run on, see [map_evoland()]
    #' @param id_run Integer; the run whose selected predictors are scored, and whose
    #'   `id_run` the scores carry
    #' @param ... Additional arguments passed to `flt`.
    get_pred_filter_score = function(
      filter = "correlation",
      id_trans = NULL,
      compute = "default",
      id_run = 0L,
      ...
    ) {
      create_method_binding(get_pred_filter_score)
    },

    #' @description
    #' Predict the raw transition potential for a given period and store in
    #' `trans_pot_t`, see [predict_trans_pot()]. Raw potentials are per-transition
    #' model probabilities (not yet allocation-ready); use [adjusted_trans_pot_v()]
    #' to obtain column-scaled, row-closed values.
    #' @param id_period_post Integerish, posterior period of the transition potential interval
    #' @param select_score Character string; mlr3 measure ID (e.g. `"classif.auc"`) used
    #' to select model for extrapolation
    #' @param select_maximize Logical; maximize (`TRUE`) or minimize (`FALSE`) the score.
    #' @param force Logical; predict even if `trans_pot_t` already holds potentials for
    #' `id_run` and the period.
    #' @param id_run Integer; the run to predict for, and to write the potentials under.
    predict_trans_pot = function(
      id_period_post,
      select_score,
      select_maximize,
      force = FALSE,
      id_run = 0L
    ) {
      create_method_binding(predict_trans_pot)
    },

    #' @description Get the transition rates that were observed, see [trans_rates_t]
    #' @param id_run Integer; the run whose land use is read and whose `id_run` the rates
    #'   carry
    get_obs_trans_rates = function(id_run = 0L) {
      create_method_binding(get_obs_trans_rates)
    },

    # TODO the following pattern is different from the create_method_binding used elsewhere.
    # should be fixed together with the other evoland_db$set calls in evoland_db_views.R

    #' @description
    #' Land use transitions between consecutive periods, derived from `lulc_data_t`: one row
    #' per cell and period, with its anterior and posterior class. See [evoland_db_views].
    #' @param id_run Integer; the run whose land use is read, through its lineage.
    trans_v = function(id_run = 0L) {
      stop("implemented by evoland_db_views.R via $set()")
    },

    #' @description
    #' Return allocation-ready transition potentials for a given posterior period.
    #' Raw potentials stored in `trans_pot_t` are column-scaled to match target
    #' transition rates and row-closed so per-cell change probabilities sum to at
    #' most 1.  See [evoland_db_views] for details.
    #' @param id_period_post Integer posterior period ID.
    #' @param id_run Integer; the run whose demand (`trans_rates_t`) the potentials are
    #' scaled to.
    #' @param id_run_trans_pot Integer; the run whose raw potentials are read.
    adjusted_trans_pot_v = function(
      id_period_post,
      id_run = 0L,
      id_run_trans_pot = id_run
    ) {
      stop("implemented by evoland_db_views.R via $set()")
    }
  ),

  # Active Bindings ----
  active = list(
    #' @field coords_t Get or upsert [coords_t]
    coords_t = create_table_binding("coords_t", "write_once"),
    #' @field periods_t Get or upsert [periods_t]
    periods_t = create_table_binding("periods_t", "write_once"),
    #' @field lulc_meta_t Get or upsert [lulc_meta_t]
    lulc_meta_t = create_table_binding("lulc_meta_t", "upsert"),
    #' @field lulc_data_t Get or upsert [lulc_data_t]
    lulc_data_t = create_table_binding("lulc_data_t", "upsert"),
    #' @field pred_data_t Get or upsert [pred_data_t]
    pred_data_t = create_table_binding("pred_data_t", "upsert"),
    #' @field pred_meta_t Get or upsert [pred_meta_t]
    pred_meta_t = create_table_binding("pred_meta_t", "upsert"),
    #' @field trans_meta_t Get or upsert [trans_meta_t]
    trans_meta_t = create_table_binding("trans_meta_t", "upsert"),
    #' @field trans_viability_t Get or upsert [trans_viability_t]
    trans_viability_t = create_table_binding("trans_viability_t", "upsert"),
    #' @field trans_preds_t Get or upsert [trans_preds_t]; deselect a predictor by setting
    #' its `is_selected` to `FALSE`
    trans_preds_t = create_table_binding("trans_preds_t", "upsert"),
    #' @field trans_rates_t Get or upsert [trans_rates_t]
    trans_rates_t = create_table_binding("trans_rates_t", "upsert"),
    #' @field trans_models_t Get or upsert [trans_models_t]
    trans_models_t = create_table_binding("trans_models_t", "upsert"),
    #' @field alloc_params_t Get or upsert [alloc_params_t]
    alloc_params_t = create_table_binding("alloc_params_t", "upsert"),
    #' @field trans_pot_t Get or upsert raw transition potentials [trans_pot_t].
    #' These are per-transition model probabilities stored by [predict_trans_pot()].
    #' Use [adjusted_trans_pot_v()] for allocation-ready values.
    trans_pot_t = create_table_binding("trans_pot_t", "upsert"),
    #' @field neighbors_t Get or upsert [neighbors_t]
    neighbors_t = create_table_binding("neighbors_t", "write_once"),
    #' @field reporting_t Get or upsert [reporting_t]
    reporting_t = create_table_binding("reporting_t", "upsert"),
    #' @field runs_t Get or upsert [runs_t]
    runs_t = create_table_binding("runs_t", "upsert")
  )
)

# The table_spec() of every table, by name; read by get_evoland_db_read_expr() and
# devdocs/er_diagram.R
EVOLAND_SCHEMA <- list(
  ALLOC_PARAMS_T,
  COORDS_T,
  LULC_DATA_T,
  LULC_META_T,
  NEIGHBORS_T,
  PERIODS_T,
  PRED_DATA_T,
  PRED_META_T,
  REPORTING_T,
  RUNS_T,
  TRANS_META_T,
  TRANS_MODELS_T,
  TRANS_POT_T,
  TRANS_PREDS_T,
  TRANS_RATES_T,
  TRANS_VIABILITY_T
)
names(EVOLAND_SCHEMA) <- vapply(EVOLAND_SCHEMA, \(spec) spec[["name"]], character(1))
