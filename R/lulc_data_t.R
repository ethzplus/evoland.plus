LULC_DATA_T <- table_spec(
  "lulc_data_t",
  columns = c(id_run = "int", id_coord = "int", id_lulc = "int", id_period = "int"),
  descriptions = c(
    id_run = "Foreign key to [runs_t]",
    id_coord = "Foreign key to [coords_t]",
    id_lulc = "Foreign key to [lulc_meta_t]",
    id_period = "Foreign key to [periods_t]"
  ),
  key_cols = c("id_run", "id_coord", "id_period"),
  partition_cols = "id_run",
  # run-scoped: read through the lineage, one slice per period
  inherit_by = "id_period",
  allow_extra_cols = FALSE
)

#' Create LULC Data Table
#'
#' Creates an `lulc_data_t` table and validates that it matches the schema. To lay it out as
#' a raster, use `terra::rast(x, coords = db$coords_t)`, see [terra_methods].
#'
#' @name lulc_data_t
#' @aliases lulc_data_t-class
#' @include ducklake_db_utils.R
#'
#' @param x An object that can be passed to [data.table::setDT()]
#'
#' @eval table_spec_rd(LULC_DATA_T)
#'
#' @export
as_lulc_data_t <- function(x) {
  as_table_t(x, LULC_DATA_T)
}

#' @export
#' @rdname lulc_data_t
#' @param nrow see [data.table::print.data.table]
#' @param ... passed to [data.table::print.data.table]
print.lulc_data_t <- function(x, nrow = 10, ...) {
  if (!has_spec_cols(x, LULC_DATA_T)) {
    return(NextMethod())
  }
  if (nrow(x) > 0) {
    n_coords <- data.table::uniqueN(x[["id_coord"]])
    n_lulc <- data.table::uniqueN(x[["id_lulc"]])
    n_periods <- data.table::uniqueN(x[["id_period"]])

    cat(glue::glue(
      "LULC Data Table\n",
      "Observations: {nrow(x)}\n",
      "Coordinates: {n_coords}, LULC classes: {n_lulc}, Periods: {n_periods}\n\n"
    ))
  } else {
    cat("LULC Data Table (empty)\n")
  }
  NextMethod(nrow = nrow, ...)
  invisible(x)
}
