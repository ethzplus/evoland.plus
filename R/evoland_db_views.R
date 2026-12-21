# The observed transitions of a run as a subquery, see inst/trans_read.sql: a self-join of
# lulc_data_t over every period, so it reads one run's lineage rather than every run at once
trans_read_expr <- function(self, id_run = 0L) {
  stopifnot("id_run must be a single integer" = is_scalar_integerish(id_run))
  assert_runs_exist(self, id_run)
  self$interpolate_sql(
    read_sql("trans_read.sql"),
    runs_read_expr = self$get_read_expr("runs_t"),
    lulc_data_read_expr = self$get_read_expr("lulc_data_t")
  )
}

#' Land Use Transitions
#'
#' @description
#' The land use transitions between consecutive periods, derived from [lulc_data_t]: one row
#' per coordinate point and period, with its class in the previous period
#' (`id_lulc_anterior`) and in the period itself (`id_lulc_posterior`). It joins every period
#' of the land use with itself, so it reads the lineage of one run rather than every run at
#' once.
#'
#' @param db An [evoland_db] instance
#' @param id_run Integer; the run whose land use is read, through its lineage.
#'
#' @return A [data.table::data.table()] with `id_period`, `id_lulc_anterior`,
#'   `id_lulc_posterior` and `id_coord`.
#' @include evoland_db.R
#' @export
trans_v <- function(db, id_run = 0L) {
  db$get_query("from {trans_read_expr(db, id_run)}")
}

#' Allocation-Ready Transition Potentials
#'
#' @description
#' The raw potentials stored in [trans_pot_t] are per-transition model probabilities, not
#' calibrated to the transition demand. This view applies two adjustments (c.f. Mazy, 2022,
#' section 2.5):
#'
#' 1. Column scaling: each transition's raw potentials are multiplied by
#'    `rate / mean_potential`, so that their mean matches the target transition rate from
#'    [trans_rates_t].
#' 2. Row closure: where the column-scaled probabilities of a coordinate point sum to more
#'    than 1, all of its values are divided by that sum. The implicit "no-change" probability
#'    is 1 minus the sum of the stored values.
#'
#' Where a transition's potentials are concentrated on few cells, the closure lowers their mean
#' below the rate. [allocate()] stops where this, or a transition without any positive
#' potential, leaves less change than demanded; this view returns the closed values as they are.
#'
#' @param db An [evoland_db] instance
#' @param id_period_post Integer posterior period ID.
#' @param id_run Integer; the run whose demand (`trans_rates_t`) the potentials are scaled to.
#' @param id_run_trans_pot Integer; the run whose raw potentials are read, by default the same.
#'
#' @return A [data.table::data.table()] with `id_trans`, `id_coord`, `id_period_post` and
#'   `value`.
#' @export
trans_pot_v <- function(db, id_period_post, id_run = 0L, id_run_trans_pot = id_run) {
  stopifnot(
    "id_period_post must be a single integer" = is_scalar_integerish(id_period_post),
    "id_run must be a single integer" = is_scalar_integerish(id_run),
    "id_run_trans_pot must be a single integer" = is_scalar_integerish(id_run_trans_pot)
  )

  assert_runs_exist(db, c(id_run, id_run_trans_pot))
  db$get_query(
    read_sql("trans_pot.sql"),
    runs_read_expr = db$get_read_expr("runs_t"),
    trans_pot_read_expr = db$get_read_expr("trans_pot_t"),
    trans_rates_read_expr = db$get_read_expr("trans_rates_t")
  )
}
