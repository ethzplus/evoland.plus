# Shared test helper — provides make_test_db() for integration tests.
# Source this from any test file that needs a populated evoland_db.
#
# Usage:
#   source(file.path(system.file("tinytest", package = "evoland.plus"), "helper_testdb.R"))
#   db <- make_test_db()

#' Create a fully-populated evoland_db in a temp directory
#'
#' Populates: coords_t, periods_t, lulc_meta_t, lulc_data_t,
#'   trans_meta_t, trans_viability_t, pred_meta_t, pred_data_t_float,
#'   neighbor predictors, trans_preds_t.
#'
#' @param include_neighbors bool, run add_predictor_neighbors()
#' @param include_trans_preds bool, assign derive_trans_preds_t()
#' @param include_alloc_params bool, derive the perturbed alloc_params_t. The
#'   runs_t lineage is always created, since most callers want it and it is
#'   cheap; this is only the ~1s of parameter perturbation on top.
#' @return An evoland_db object in a temporary directory.
make_test_db <- function(
  include_neighbors = TRUE,
  include_trans_preds = TRUE,
  include_alloc_params = TRUE
) {
  test_dir <- tempfile("evoland_fixture_")
  db <- evoland_db$new(test_dir)

  # synthetic tables
  db$coords_t <- evoland.plus:::test_coords_t
  db$periods_t <- evoland.plus:::test_periods_t
  db$lulc_meta_t <- evoland.plus:::test_lulc_meta_t[order(id_lulc)]
  db$lulc_data_t <- evoland.plus:::test_lulc_data_t
  db$pred_meta_t <- evoland.plus:::test_pred_meta_t[order(id_pred)]
  db$pred_data_t <- evoland.plus:::test_pred_data_t

  # derived tables
  db$trans_meta_t <- derive_trans_meta_t(db)
  db$trans_viability_t <- derive_trans_viability_t(db, min_cardinality_abs = 5L)

  if (include_neighbors) {
    suppressMessages(add_predictor_neighbors(db, distance_breaks = c(100, 500, 1000)))
  }

  if (include_trans_preds) {
    db$trans_preds_t <- derive_trans_preds_t(db)
  }

  # the run lineage is what most callers are after and costs ~0.1s; deriving
  # the perturbed parameters costs ~1s, so only the allocation tests pay for it
  db$runs_t <-
    data.table::data.table(
      id_run = 0L:3L,
      parent_id_run = c(NA, 0L, 0L, 0L),
      description = c("base", "unperturbed", "perturbation 1", "perturbation 2")
    ) |>
    as_runs_t()

  if (include_alloc_params) {
    best_estimate <- suppressMessages(derive_alloc_params_t(db, id_run = 1L))
    # runs 2 and 3 jitter frac_expander around the best estimate on run 1; seeded, so that the
    # fixture does not depend on what the test files run before drew
    set.seed(1L)
    perturbed <- lapply(2:3, function(perturbed_run) {
      jittered <- best_estimate[["frac_expander"]] + stats::rnorm(nrow(best_estimate), sd = 0.1)
      jittered <- pmax(0, pmin(1, jittered))
      data.table::copy(best_estimate)[, `:=`(
        id_run = perturbed_run,
        frac_expander = jittered,
        frac_patcher = 1 - jittered
      )]
    })
    db$alloc_params_t <- as_alloc_params_t(data.table::rbindlist(
      c(list(best_estimate), perturbed),
      use.names = TRUE
    ))
  }

  db
}

# mirai daemons that can load the package under test. They are new R processes: an installed
# package is found through the library this process loaded it from, which
# tinytest::build_install_test() leaves off .libPaths(); under pkgload::load_all() there is
# no installed package, so the daemons load the source as well
test_daemons <- function(n, ...) {
  package_path <- find.package("evoland.plus")
  Sys.setenv(
    R_LIBS = paste(c(dirname(package_path), .libPaths()), collapse = .Platform$path.sep)
  )
  mirai::daemons(n, ...)
  if ("pkgload" %in% loadedNamespaces() && pkgload::is_dev_package("evoland.plus")) {
    mirai::everywhere(pkgload::load_all(path, quiet = TRUE), path = package_path, ...)
  }
}
