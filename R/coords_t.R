COORDS_T <- table_spec(
  "coords_t",
  columns = c(id_coord = "int", lon = "float", lat = "float"),
  descriptions = c(
    id_coord = "Unique ID for each coordinate point",
    lon = "Longitude/x coordinate, in the unit of the CRS",
    lat = "Latitude/y coordinate, in the unit of the CRS"
  ),
  key_cols = "id_coord",
  allow_extra_cols = FALSE
)

#' Coordinate Tables
#'
#' Create and validate `coords_t` objects, describing the base set of coordinate points
#' upon which your land use model is intended to run. Because the coordinates are
#' declared as points, you can describe sparse domains (e.g. following polity
#' boundaries) or with arbitrary distribution (e.g. square, hexagonal, voronoi, polygon
#' tessellations).
#'
#' `as_coords_t()` casts and validates a table. For a [terra::SpatRaster] with an EPSG CRS,
#' it returns one coordinate point per cell, numbered row by row from the top left; the
#' raster's values are ignored.
#'
#' @param x A table that can be coerced to a valid `coords_t` object, or a
#'   [terra::SpatRaster] whose cell centers become the coordinate points.
#' @param ... For `as_coords_t()`, passed on to its methods; for `print()`, passed to
#'   [data.table::print.data.table]
#'
#' @name coords_t
#' @aliases coords_t-class
#' @include ducklake_db_utils.R
NULL

#' @rdname coords_t
#' @eval table_spec_rd(COORDS_T)
#' @examples
#' # a square grid of 100 m cells
#' terra::rast(
#'   terra::ext(2697000, 2698000, 1252000, 1253000),
#'   resolution = 100,
#'   crs = "EPSG:2056"
#' ) |>
#'   as_coords_t()
#' @export
as_coords_t <- function(x, ...) {
  UseMethod("as_coords_t")
}

#' @export
as_coords_t.default <- function(x, ...) {
  as_table_t(x, COORDS_T)
}

#' @rdname coords_t
#' @export
as_coords_t.SpatRaster <- function(x, ...) {
  epsg <- as.integer(terra::crs(x, describe = TRUE)[["code"]])
  stopifnot("the raster's CRS must have an EPSG code" = !is.na(epsg))
  extent <- terra::ext(x)
  cell_centers <- terra::crds(x, na.rm = FALSE)

  data.table::data.table(
    id_coord = seq_len(nrow(cell_centers)),
    lon = cell_centers[, "x"],
    lat = cell_centers[, "y"]
  ) |>
    # the grid's description, read by the conversions to and from terra
    data.table::setattr("epsg", epsg) |>
    data.table::setattr("xmin", extent$xmin[[1]]) |>
    data.table::setattr("xmax", extent$xmax[[1]]) |>
    data.table::setattr("ymin", extent$ymin[[1]]) |>
    data.table::setattr("ymax", extent$ymax[[1]]) |>
    data.table::setattr("resolution", terra::res(x)[1]) |>
    as_coords_t()
}

#' @export
#' @rdname coords_t
#' @param nrow see [data.table::print.data.table]
print.coords_t <- function(x, nrow = 10, ...) {
  if (!has_spec_cols(x, COORDS_T)) {
    return(NextMethod())
  }
  if (nrow(x) > 1) {
    cat(glue::glue(
      "Coordinate Table\n",
      "longitude (x) range: [{min(x[['lon']])}, {max(x[['lon']])}]\n",
      "latitude  (y) range: [{min(x[['lat']])}, {max(x[['lat']])}]\n\n"
    ))
  } else {
    cat("Coordinate Table\n")
  }
  NextMethod(nrow = nrow, ...)
  invisible(x)
}
