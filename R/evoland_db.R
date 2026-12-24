#' @title `evoland_db` - R6 Class for lulc data management
#'
#' @description
#' An R6 class that provides an interface to a folder-based data storage system
#' for the evoland.plus package. This class uses DuckDB for in-memory SQL operations
#' while persisting data to a DuckLake catalog on disk.
#'
#' Inherits from [ducklake_db] for generic database operations. A table's field, such as
#' `db$lulc_data_t`, and `$fetch()` return the rows of every run as stored. To read a table as
#' one run sees it, pass the run to `$fetch()`, e.g. `db$fetch("lulc_data_t", id_run = 1L)`.
#'
#' @seealso
#' The workflow steps and the views that take parameters are functions taking the database
#' first, e.g. [add_predictor()], [derive_trans_preds_t()], [fit_full_models()],
#' [predict_trans_pot()], [allocate()], [trans_v()], [figure_of_merit_v()].
#'
#' @include ducklake_db.R ducklake_db_utils.R alloc_params_t.R coords_t.R lulc_data_t.R
#' @include lulc_meta_t.R periods_t.R pred_data_t.R pred_meta_t.R
#' @include runs_t.R trans_meta_t.R trans_models_t.R trans_pot_t.R trans_preds_t.R
#' @include trans_demand_t.R trans_viability_t.R
#' @export

evoland_db <- R6::R6Class(
  classname = "evoland_db",
  inherit = ducklake_db,

  ## Public Methods ----
  public = list(
    #' @description
    #' Initialize a new evoland_db object. Unless it is read-only, creates the tables that the
    #' database does not have yet, empty, and the base run.
    #' @param path Character. Path to the data folder; may be omitted
    #' when both `catalog` and `data_path` are given, see [ducklake_db].
    #' @param read_only Logical. If TRUE, the catalog is attached read-only and nothing is
    #' created.
    #' @param catalog Character. DuckLake catalog connection, see [ducklake_db].
    #' @param data_path Character. DuckLake data files location, see [ducklake_db].
    #' @param sqlite_journal_mode Character. Journal mode for a SQLite catalog, see [ducklake_db].
    #' @param expire_older_than,delete_older_than Retention for `$checkpoint()`, see [ducklake_db].
    #' @param binding_timeout Seconds a read through a table binding may take, see [ducklake_db].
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
      binding_timeout = 2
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
        private$declare_schema()
      }
      invisible(self)
    },

    #' @description
    #' Get SQL expression to read a table, as stored or as one run reads it through its
    #' lineage, see [runs_t]. Inherited rows keep the `id_run` of the ancestor that stores
    #' them. Set `id_run` to your run before committing them, or they overwrite the ancestor's.
    #' @param table_name Character string table name
    #' @param id_run Integer, the run whose lineage is read. `NULL` (default) reads the rows
    #' of every run as stored. `$fetch()` passes its `id_run` on to this method.
    #' @return Character string SQL expression (a composable subquery)
    get_read_expr = function(table_name, id_run = NULL) {
      get_evoland_db_read_expr(self, super, table_name, id_run)
    },

    #' @description
    #' Run DuckLake's `CHECKPOINT`, see [ducklake_db]. First brings the index of slices back in
    #' line with the data, for SQL that wrote to a table without it, see [stale_slices_v()].
    #' @return Snapshot counts before and after, invisibly
    checkpoint = function() {
      for (spec in Filter(\(spec) spec[["index_slices"]], EVOLAND_SCHEMA)) {
        private$repair_slices(spec[["name"]])
      }
      super$checkpoint()
    },

    #' @description Print method for evoland_db
    #' @param ... passed to super$print
    print = function(...) {
      super$print(...)
    }
  ),

  # Active Bindings ----
  active = list(
    #' @field coords_t Get [coords_t], or write it once
    coords_t = create_table_binding("coords_t", "write_once"),
    #' @field periods_t Get [periods_t], or write it once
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
    #' @field trans_demand_t Get or upsert [trans_demand_t]
    trans_demand_t = create_table_binding("trans_demand_t", "upsert"),
    #' @field trans_models_t Get or upsert [trans_models_t]
    trans_models_t = create_table_binding("trans_models_t", "upsert"),
    #' @field alloc_params_t Get or upsert [alloc_params_t]
    alloc_params_t = create_table_binding("alloc_params_t", "upsert"),
    #' @field trans_pot_t Get or upsert raw transition potentials [trans_pot_t].
    #' These are per-transition model probabilities stored by [predict_trans_pot()].
    #' Use [trans_pot_v()] for allocation-ready values.
    trans_pot_t = create_table_binding("trans_pot_t", "upsert"),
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

  ## Private Methods ----
  private = list(
    # Creates what the database lacks of the tables of EVOLAND_SCHEMA, their indexes of slices,
    # the views that read them through the run lineage, and the base run, so that queries can
    # rely on every table and its column types from the start
    declare_schema = function() {
      run_scoped <- Filter(\(spec) length(spec[["inherit_by"]]), EVOLAND_SCHEMA)
      indexed <- Filter(\(spec) spec[["index_slices"]], EVOLAND_SCHEMA)
      declared <- c(
        names(EVOLAND_SCHEMA),
        slices_table_name(names(indexed)),
        "runs_lineage_v",
        lineage_view_name(names(run_scoped), "nearest"),
        lineage_view_name(names(run_scoped), "resolved")
      )
      existing <- self$get_query(
        "select table_name from information_schema.tables where table_catalog = 'dl_db'",
        as_atomic = TRUE
      )
      # the usual case, which needs no transaction
      if (all(declared %in% existing)) {
        return(invisible(NULL))
      }

      # one snapshot; a retry after another process declared the schema creates nothing
      self$transaction({
        for (spec in EVOLAND_SCHEMA) {
          private$create_table(
            spec[["name"]],
            table_spec_sql_types(spec),
            partition_cols = spec[["partition_cols"]],
            metadata = table_spec_metadata(spec)
          )
        }
        for (spec in indexed) {
          private$create_table(
            slices_table_name(spec[["name"]]),
            table_spec_sql_types(spec)[private$slice_cols(spec[["name"]])]
          )
        }
        create_view <- function(view_name, query) {
          self$execute("create view if not exists dl_db.{`view_name`} as {query}")
        }
        create_view("runs_lineage_v", DBI::SQL(read_sql("runs_lineage_v.sql")))
        for (spec in run_scoped) {
          table_name <- spec[["name"]]
          nearest_view <- lineage_view_name(table_name, "nearest")
          slices_table <- if (spec[["index_slices"]]) slices_table_name(table_name) else table_name
          create_view(
            nearest_view,
            nearest_sql(self, self$get_read_expr(slices_table), spec[["inherit_by"]])
          )
          create_view(
            lineage_view_name(table_name, "resolved"),
            resolved_sql(
              self,
              self$get_read_expr(table_name),
              self$get_read_expr(nearest_view),
              spec[["inherit_by"]]
            )
          )
        }
        # only when missing: upserting the base run would reset its rng_seed and
        # id_period_eval_start
        if (self$row_count("runs_t", where = "id_run = 0") == 0L) {
          self$commit(as_runs_t(), "runs_t", method = "upsert")
        }
      })
      invisible(NULL)
    },

    internal_tables = function() {
      indexed <- Filter(\(spec) spec[["index_slices"]], EVOLAND_SCHEMA)
      c(super$internal_tables(), slices_table_name(names(indexed)))
    },

    ### Slice Index ----
    # Which slices each run holds, one row per run and slice, for the tables with
    # `index_slices`. It is written in the transaction that writes the data. A row only states
    # what its own run holds, never what another run inherits from it: a run registered at the
    # same time by another process would not be seen, and its row would be wrong from then on.

    # The columns of the index of a table, NULL for a table without one
    slice_cols = function(table_name) {
      spec <- EVOLAND_SCHEMA[[table_name]]
      if (isTRUE(spec[["index_slices"]])) c("id_run", spec[["inherit_by"]])
    },

    on_commit = function(table_name, method) {
      if (is.null(private$slice_cols(table_name))) {
        return(invisible(NULL))
      }
      if (method == "overwrite") {
        self$execute("delete from dl_db.{`slices_table_name(table_name)`}")
      }
      private$insert_slices(table_name, DBI::SQL("new_data_v"))
    },

    # Only inserts, as concurrent inserts into one table do not conflict; two processes that
    # append to the same new slice leave two equal rows, which readers have to tolerate
    insert_slices = function(table_name, source) {
      cols <- private$slice_cols(table_name)
      slices_table <- slices_table_name(table_name)
      self$execute(
        "insert into dl_db.{`slices_table`} by name
         select distinct {`cols`*} from {source}
         anti join dl_db.{`slices_table`} using ({`cols`*})"
      )
    },

    repair_slices = function(table_name) {
      cols <- private$slice_cols(table_name)
      self$transaction({
        self$execute(
          "create or replace temp table held_slices as
           select distinct {`cols`*} from dl_db.{`table_name`}"
        )
        self$execute(
          "delete from dl_db.{`slices_table_name(table_name)`}
           where ({`cols`*}) not in (select ({`cols`*}) from held_slices)"
        )
        private$insert_slices(table_name, DBI::SQL("held_slices"))
      })
    },

    delete_rows = function(table_name, where_clause) {
      cols <- private$slice_cols(table_name)
      if (is.null(cols)) {
        return(super$delete_rows(table_name, where_clause))
      }
      slices_table <- slices_table_name(table_name)
      self$transaction({
        self$execute(
          "create or replace temp table touched_slices as
           select distinct {`cols`*} from dl_db.{`table_name`} {where_clause}"
        )
        n_deleted <- super$delete_rows(table_name, where_clause)
        # a run must not hold on to an emptied slice, or it no longer inherits it
        self$execute(
          "delete from dl_db.{`slices_table`}
           where ({`cols`*}) in (
             select ({`cols`*})
             from touched_slices
             anti join (
               select distinct {`cols`*}
               from dl_db.{`table_name`} semi join touched_slices using ({`cols`*})
             ) using ({`cols`*})
           )"
        )
        n_deleted
      })
    }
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
  RUNS_T,
  TRANS_META_T,
  TRANS_MODELS_T,
  TRANS_POT_T,
  TRANS_PREDS_T,
  TRANS_DEMAND_T,
  TRANS_VIABILITY_T
)
names(EVOLAND_SCHEMA) <- vapply(EVOLAND_SCHEMA, \(spec) spec[["name"]], character(1))
