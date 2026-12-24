# The land use transitions of a run as a subquery, see inst/trans_read.sql: a self-join of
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
#'    [trans_demand_t].
#' 2. Row closure: where the column-scaled probabilities of a coordinate point sum to more
#'    than 1, all of its values are divided by that sum. The implicit "no-change" probability
#'    is 1 minus the sum of the stored values.
#'
#' The second step can lower a transition's mean potential below its rate, if its potentials
#' are concentrated on few cells.
#' The view returns such values as they are; [allocate()] stops with an error.
#'
#' @param db An [evoland_db] instance
#' @param id_period_post Integer posterior period ID.
#' @param id_run Integer; the run whose demand (`trans_demand_t`) the potentials are scaled to.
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
    trans_demand_read_expr = db$get_read_expr("trans_demand_t")
  )
}

#' Check the Index of Slices
#'
#' @description
#' For the large tables ([lulc_data_t], [pred_data_t], [trans_pot_t]), the database keeps an
#' index of the slices each run holds, e.g. `lulc_data_slices_t`, and reads through the lineage
#' of a run rely on it. Everything written with [evoland_db] keeps it up to date. SQL that
#' writes to these tables directly, here or in another program, has to write the index too, in
#' the same transaction: a slice that is not indexed is not read, and a run whose indexed slice
#' has no data reads nothing instead of its ancestor's.
#'
#' `stale_slices_v()` finds such slices, and `db$checkpoint()` corrects the index for them. Both
#' scan the data of every run.
#'
#' @param db An [evoland_db] instance
#'
#' @return A [data.table::data.table()] with one row per slice that differs, none if the index
#'   is up to date: `table_name`; `problem`, either `"not indexed"` or `"no data"`; `id_run`;
#'   and the columns that form a slice of any of the tables, `NA` where they do not apply.
#' @export
stale_slices_v <- function(db) {
  indexed <- Filter(\(spec) spec[["index_slices"]], EVOLAND_SCHEMA)
  per_table <- lapply(indexed, function(spec) {
    cols <- c("id_run", spec[["inherit_by"]])
    db$interpolate_sql(
      "select
         {spec[['name']]} as table_name,
         case when is_indexed then 'no data' else 'not indexed' end as problem,
         {`cols`*}
       from (select distinct {`cols`*}, true as has_data from {db$get_read_expr(spec[['name']])})
       full join (
         select distinct {`cols`*}, true as is_indexed
         from {db$get_read_expr(slices_table_name(spec[['name']]))}
       ) using ({`cols`*})
       where has_data is null or is_indexed is null"
    )
  })
  db$get_query("{glue::glue_sql_collapse(per_table, sep = ' union all by name ')} order by all")
}
