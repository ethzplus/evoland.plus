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
  index_slices = TRUE,
  allow_extra_cols = FALSE
)

#' Create LULC Data Table
#'
#' Creates an `lulc_data_t` table and validates that it matches the schema. To lay it out as
#' a raster, use `terra::rast(x, coords = db$coords_t)`, see [terra_methods].
#'
#' A run inherits LULC data per period, see [runs_t]. Its own rows for a period replace all of
#' the ancestor's, so store each period with every coordinate point.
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

#' Land Use Area per Run and Period
#'
#' @description
#' This is currently a bit of a misnomer: it shows the _number_ of cells of each
#' land use class plus its _share_ of all cells per run and period. Each run
#' reads [lulc_data_t] through its lineage, so it also reports the periods it
#' inherits from its ancestors. Because coordinate points in [coords_t] do not
#' currently carry per-coordinate surface areas, we simply return counts. Because
#' a [coords_t] with a regular tiling (e.g. square raster) in a projected CRS has
#' an equal area per tile, these counts can  be converted to absolute areas.
#' Irregular domains or grids in a geographic CRS whose cells differ in area are
#' not sensibly supported yet.
#'
#' For [coords_t] built from a raster in a projected CRS, the area is `n_cells`
#' times the square of the `resolution` attribute of `db$coords_minimal`.
#'
#' @param db An [evoland_db] instance
#' @param id_run Optional integer vector of run IDs; `NULL` (default) reads every run.
#'
#' @return A [data.table::data.table()] with `id_run`, `id_period`, `id_lulc`, `n_cells` and
#'   `share`, one row per class that occurs in a run's period.
#' @export
lulc_area_v <- function(db, id_run = NULL) {
  stopifnot("id_run must be NULL or integers" = is.null(id_run) || is_integerish(id_run))
  assert_runs_exist(db, id_run)
  db$get_query(
    read_sql("lulc_area.sql"),
    runs_read_expr = db$get_read_expr("runs_t"),
    lulc_data_read_expr = db$get_read_expr("lulc_data_t"),
    all_runs = is.null(id_run)
  )
}
