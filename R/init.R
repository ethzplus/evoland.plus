# Run upon loading (!= attachment) and unloading of the package

.onLoad <- function(libname, pkgname) {
  cache_path <-
    Sys.getenv(
      "EVOLAND_CACHEDIR",
      unset = "~/evoland_cache"
    ) |>
    path.expand()

  options("evoland.plus.cachedir" = cache_path)
}

.onUnload <- function(libpath) {
  options(evoland.plus.cachedir = NULL)
}

#' @importFrom data.table :=
#' @importFrom data.table %chin%
.datatable.aware <- TRUE

# rcpp imports
#' @importFrom Rcpp sourceCpp
#' @useDynLib evoland.plus, .registration = TRUE
NULL

# terra's S4 generics, for the methods in R/util_terra.R
#' @importMethodsFrom terra rast extract
NULL

# silence R CMD check complaints - it doesn't see :: namespace imports inside/around R6 constructors
#' @importFrom DBI dbConnect
#' @importFrom duckdb duckdb
#' @importFrom R6 R6Class
NULL

# Column names and data.table specials used in non-standard evaluation (`j`/`by`/`on`
# expressions, `:=`). R CMD check's codetools pass cannot see through data.table NSE and
# reports each of them as "no visible binding for global variable" in a NOTE; declaring
# them here silences the false positive
# Regenerate after adding NSE expressions with:
#   tools:::.check_code_usage_in_package("evoland.plus")
utils::globalVariables(c(
  ".",
  ".evoland_worker_db", # set on mirai daemons by map_evoland()
  ".I",
  ".N",
  ".SD",
  ".stop", # mirai_map() collection option
  "area",
  "block",
  "cardinality",
  "catalog", # set on mirai daemons by map_evoland()
  "cell",
  "cells",
  "chunk",
  "class_name",
  "classes",
  "context_run",
  "count",
  "count_demanded",
  "count_realized",
  "crossval_predictions",
  "data_path", # set on mirai daemons by map_evoland()
  "description",
  "did_transition",
  "distance_max",
  "distance_min",
  "end_date",
  "error_message",
  "found_files",
  "frac_expander",
  "frequency_rel",
  "i.area",
  "i.block",
  "i.crossval_predictions",
  "i.crossval_score",
  "i.gain",
  "i.id_lulc",
  "i.id_lulc_anterior",
  "i.id_lulc_posterior",
  "i.id_period",
  "i.loss",
  "i.period_length_d",
  "i.quota",
  "i.value",
  "id_coord",
  "id_lulc",
  "id_lulc_anterior",
  "id_lulc_posterior",
  "id_period",
  "id_period_eval_start",
  "id_period_observed",
  "id_pred",
  "id_run",
  "id_sel",
  "id_trans",
  "ids",
  "is_extrapolated",
  "is_persistence",
  "is_selected",
  "is_viable",
  "label",
  "lat",
  "learner_id",
  "learner_spec",
  "local_filename",
  "local_path",
  "lon",
  "lower",
  "md5sum",
  "md5sum_actual",
  "mean_date",
  "mean_patch_size",
  "N",
  "n_anterior",
  "n_cells",
  "n_cells_covered",
  "n_daemons", # set on mirai daemons by map_evoland()
  "n_expander",
  "n_rows",
  "name",
  "neighbor_relation",
  "no_found_files",
  "observed_length_d",
  "outflow",
  "patch_elongation",
  "patch_size_variance",
  "period_length_d",
  "period_length_y",
  "periods",
  "potentials_run",
  "pretty_name",
  "probability",
  "quota",
  "rank_trans",
  "rate",
  "rate_demanded",
  "rate_realized",
  "reachable",
  "read_only", # set on mirai daemons by map_evoland()
  "rng_seed",
  "shape",
  "sources",
  "start_date",
  "to_download",
  "V1",
  "value"
))
