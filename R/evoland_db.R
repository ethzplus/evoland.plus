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
#' The workflow steps and the views that take parameters are functions taking the database
#' first, e.g. [add_predictor()], [derive_trans_preds_t()], [fit_full_models()],
#' [predict_trans_pot()], [allocate()], [trans_v()], [figure_of_merit_v()].
#'
#' @include ducklake_db.R ducklake_db_utils.R alloc_params_t.R coords_t.R lulc_data_t.R
#' @include lulc_meta_t.R periods_t.R pred_data_t.R pred_meta_t.R reporting_t.R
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
    #' @param ... Named values to record in [reporting_t], the argument names as keys.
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
          set_report(self, ...)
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
    #' @field reporting_t Get or upsert [reporting_t]
    reporting_t = create_table_binding("reporting_t", "upsert"),
    #' @field runs_t Get or upsert [runs_t]
    runs_t = create_table_binding("runs_t", "upsert"),

    ## Views ----
    #' @field lulc_meta_long_v The land use metadata unrolled to one row per source class:
    #' `id_lulc`, `name`, `src_class`. Read-only.
    lulc_meta_long_v = function() {
      self$get_query(
        r"{
        select
          id_lulc,
          name,
          unnest(src_classes) as src_class
        from
          {self$get_read_expr("lulc_meta_t")}
        }"
      )
    },

    #' @field pred_sources_v The distinct `url` and `md5sum` of the predictor sources in
    #' [pred_meta_t]. Read-only.
    pred_sources_v = function() {
      self$get_query(
        r"{
        select distinct
          unnest(sources).url as url,
          unnest(sources).md5sum as md5sum
        from {self$get_read_expr("pred_meta_t")}
        where sources is not null
        }"
      )
    },

    #' @field extent The spatial extent of [coords_t], as a [terra::SpatExtent]. Read-only.
    extent = function() {
      coords_read_expr <- self$get_read_expr("coords_t")
      self$get_query(
        r"{
          select
            min(lon) as xmin,
            max(lon) as xmax,
            min(lat) as ymin,
            max(lat) as ymax
          from
            {coords_read_expr}
          }"
      ) |>
        unlist() |>
        terra::ext()
    },

    #' @field coords_minimal [coords_t] reduced to `id_coord`, `lon` and `lat`, keyed by
    #' `id_coord`, with the grid's `epsg`, extent and `resolution` as attributes. Read-only.
    coords_minimal = function() {
      coords_read_expr <- self$get_read_expr("coords_t")
      metadata <- self$get_table_metadata("coords_t")
      self$get_query(
        r"{
          select id_coord, lon, lat
          from {coords_read_expr}
          }"
      ) |>
        cast_dt_col("id_coord", "int") |>
        data.table::setkeyv("id_coord") |>
        data.table::setattr("epsg", metadata[["epsg"]]) |>
        data.table::setattr("xmin", metadata[["xmin"]]) |>
        data.table::setattr("xmax", metadata[["xmax"]]) |>
        data.table::setattr("ymin", metadata[["ymin"]]) |>
        data.table::setattr("ymax", metadata[["ymax"]]) |>
        data.table::setattr("resolution", metadata[["resolution"]])
    }
  ),

  private = list(
    # neighbor counts for training, see cached_neighbor_counts()
    neighbor_counts = NULL
  )
)

# The table_spec() of every table, by name; read by get_evoland_db_read_expr() and
# devdocs/er_diagram.R
EVOLAND_SCHEMA <- list(
  ALLOC_PARAMS_T,
  COORDS_T,
  LULC_DATA_T,
  LULC_META_T,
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
