#' Convert between tables and terra objects
#'
#' @description
#' Methods for terra's generics that move values between rasters or vectors and the tables of
#' evoland.plus, whose rows refer to coordinate points by `id_coord`:
#'
#' - `extract(x, y)` reads the values of a raster or vector `x` at the coordinate points of a
#'   [coords_t] `y`, without resampling: from the raster cell, or the geometry, that contains
#'   each point. It returns a long data.table with `id_coord`, `layer` (for a raster) or
#'   `attribute` (for a vector), and `value`.
#' - `rast(x, coords)` lays a table with `id_coord` out on the grid of `coords`: one layer of
#'   `value_col` per combination of `layer_cols`, named after them (`id_run_0_id_period_1`) and
#'   ordered by them. Without layer columns, the single layer is named after `value_col`.
#'   [lulc_data_t], [pred_data_t] and [trans_pot_t] take their metadata as `meta`:
#'   - [lulc_meta_t] sets the land use classes as the categories of every layer;
#'   - [pred_meta_t] names the layers after the predictors, `pred_<label>`, in place of
#'     `id_pred_<id>`;
#'   - [trans_meta_t] names the layers after the anterior and posterior classes,
#'     `id_lulc_anterior_<id>_id_lulc_posterior_<id>`, in place of `id_trans_<id>`.
#'
#' @param x A [terra::SpatRaster] or [terra::SpatVector] to extract from; for `rast()`, a
#'   table with `id_coord` and the class `ducklake_db_t`, such as [lulc_data_t], or any
#'   data.table passed through [as_ducklake_db_t()].
#' @param y,coords A [coords_t] with its `epsg` attribute, such as `db$coords_t`. A plain
#'   data.table of coordinates goes to terra's own method; convert it with [as_coords_t()].
#'   Selecting rows with `[` keeps both class and attribute; selecting columns keeps the class
#'   but drops the attribute.
#' @param value_col Character scalar, the column holding the values. By default, the one
#'   column of `x` that is neither `id_coord` nor in `layer_cols`.
#' @param layer_cols Character vector, the columns whose combinations make up the layers. By
#'   default, the key columns of `x` other than `id_coord`; `character()` makes one layer.
#' @param meta The metadata of `x`: a [lulc_meta_t], [pred_meta_t] or [trans_meta_t]. `NULL`
#'   leaves the layers as they are without it. For [pred_data_t] and [trans_pot_t], `meta`
#'   cannot be combined with `value_col` or `layer_cols`.
#' @param label_col Character scalar, the column of a [lulc_meta_t] or [pred_meta_t] that
#'   labels the classes or predictors: `"pretty_name"` (default) or `"name"`. Where it is
#'   `NA`, `name` is used.
#' @param na_omit Logical, whether to omit rows with `NA` values from the output.
#' @param ... For `rast()` on [lulc_data_t], [pred_data_t] and [trans_pot_t], passed on to
#'   the method for any table; otherwise not used.
#'
#' @return `extract()`: a data.table, see above. `rast()`: a [terra::SpatRaster].
#'
#' @examples
#' grid <- terra::rast(terra::ext(0, 300, 0, 300), resolution = 100, crs = "EPSG:2056")
#' coords <- as_coords_t(grid)
#' terra::values(grid) <- 1:9
#' terra::extract(grid, coords)
#'
#' lulc <- as_lulc_data_t(coords[, .(id_run = 0L, id_coord, id_lulc = 1L, id_period = 1L)])
#' terra::rast(lulc, coords = coords)
#' terra::rast(lulc, coords = coords, meta = as_lulc_meta_t(list(forest = list())))
#'
#' @name terra_methods
#' @include ducklake_db_utils.R coords_t.R lulc_data_t.R pred_data_t.R trans_pot_t.R
NULL

# terra's generics dispatch with S4; registering the table classes makes a method for a table
# win over terra's method for data.frames, which a table inherits from
methods::setOldClass(c("ducklake_db_t", "data.table", "data.frame"))
methods::setOldClass(c("coords_t", "ducklake_db_t"))
methods::setOldClass(c("lulc_data_t", "ducklake_db_t"))
methods::setOldClass(c("pred_data_t", "ducklake_db_t"))
methods::setOldClass(c("trans_pot_t", "ducklake_db_t"))

#' @rdname terra_methods
#' @export
methods::setMethod("extract", c("SpatRaster", "coords_t"), function(x, y, ..., na_omit = TRUE) {
  stopifnot("y must have the epsg attribute of a coords_t" = !is.null(attr(y, "epsg")))
  # read by cell index rather than through point geometries, which cost several times the
  # memory (ethzplus/evoland.plus#86)
  cells <- coords_cells(y, x)
  out <-
    data.table::data.table(id_coord = cells[["id_coord"]], terra::extract(x, cells[["cell"]])) |>
    data.table::melt(
      id.vars = "id_coord",
      variable.name = "layer",
      value.name = "value"
    )

  if (na_omit) {
    return(stats::na.omit(out, cols = "value"))
  }

  out
})

#' @rdname terra_methods
#' @export
methods::setMethod("extract", c("SpatVector", "coords_t"), function(x, y, ..., na_omit = TRUE) {
  stopifnot("y must have the epsg attribute of a coords_t" = !is.null(attr(y, "epsg")))
  if ("id_coord" %in% names(x)) {
    stop("x cannot have an id_coord attribute")
  }
  pts <-
    y[, .(lon, lat)] |>
    as.matrix() |>
    terra::vect(crs = paste0("epsg:", attr(y, "epsg")))

  tmp <-
    terra::extract(
      x = x,
      y = pts
    ) |>
    data.table::as.data.table() |>
    merge(
      y[, .(id.y = .I, id_coord)],
      by = "id.y"
    )

  # id.y is based on position, drop in favor of id_coord
  data.table::set(tmp, j = "id.y", value = NULL)

  # y attributes dropped by terra::extract, add back
  data.table::setcolorder(tmp, "id_coord")

  # recover original names
  # terra::extract returns data.frame with aggressive name repair
  data.table::setnames(tmp, c("id_coord", names(x)))

  out <- data.table::melt(
    tmp,
    id.vars = "id_coord",
    variable.name = "attribute",
    value.name = "value"
  )

  if (na_omit) {
    return(stats::na.omit(out, cols = "value"))
  }

  out
})

#' @rdname terra_methods
#' @export
methods::setMethod(
  "rast",
  "ducklake_db_t",
  function(x, coords, value_col = NULL, layer_cols = NULL, ...) {
    if (is.null(layer_cols)) {
      layer_cols <- setdiff(attr(x, "key_cols"), "id_coord")
    }
    if (is.null(value_col)) {
      value_col <- setdiff(names(x), c("id_coord", layer_cols))
    }
    stopifnot(
      "coords must have an epsg attribute" = !is.null(attr(coords, "epsg")),
      "value_col must name one column of x" = is_scalar_character(value_col),
      # several rows of one layer would overwrite each other's cell without an error
      "x must have one row per id_coord and layer" = {
        anyDuplicated(x, by = c(layer_cols, "id_coord")) == 0L
      }
    )
    # every layer covers the grid of all coordinate points, whatever its values
    grid <- coords_grid(coords)
    if (!length(layer_cols)) {
      return(grid_to_rast(grid, x, value_col))
    }
    layers <- split(x, by = layer_cols, sorted = TRUE)
    lapply(layers, \(layer) grid_to_rast(grid, layer, value_col)) |>
      terra::rast() |>
      stats::setNames(vapply(
        layers,
        \(layer) paste0(layer_cols, "_", layer[1L, layer_cols, with = FALSE], collapse = "_"),
        character(1)
      ))
  }
)

#' @rdname terra_methods
#' @export
methods::setMethod(
  "rast",
  "lulc_data_t",
  function(
    x,
    coords,
    meta = NULL,
    label_col = "pretty_name",
    ...
  ) {
    out <- methods::callNextMethod(x, coords, ...)
    if (is.null(meta)) {
      return(out)
    }
    classes <- meta[, .(id_lulc, label = data.table::fcoalesce(meta[[label_col]], name))]
    # terra renames a layer after the label column ("name") when its levels are set, so the
    # layer names are put back afterwards
    layer_names <- names(out)
    levels(out) <- rep(list(classes), terra::nlyr(out))
    stats::setNames(out, layer_names)
  }
)

#' @rdname terra_methods
#' @export
methods::setMethod(
  "rast",
  "pred_data_t",
  function(
    x,
    coords,
    meta = NULL,
    label_col = "pretty_name",
    ...
  ) {
    if (is.null(meta)) {
      return(methods::callNextMethod(x, coords, ...))
    }
    methods::callNextMethod(
      meta[, .(id_pred, pred = data.table::fcoalesce(meta[[label_col]], name))][x, on = "id_pred"],
      coords,
      value_col = "value",
      layer_cols = c("id_run", "id_period", "pred"),
      ...
    )
  }
)

#' @rdname terra_methods
#' @export
methods::setMethod("rast", "trans_pot_t", function(x, coords, meta = NULL, ...) {
  if (is.null(meta)) {
    return(methods::callNextMethod(x, coords, ...))
  }
  methods::callNextMethod(
    meta[, .(id_trans, id_lulc_anterior, id_lulc_posterior)][x, on = "id_trans"],
    coords,
    value_col = "value",
    layer_cols = c("id_run", "id_lulc_anterior", "id_lulc_posterior", "id_period_post"),
    ...
  )
})

#' Raster grid of a coordinate table
#'
#' @description
#' Internal helpers for the code that works on rasters (the CLUMPY and Dinamica allocators,
#' [terra_methods]): a raster covering the coordinate points, and the raster cell of each
#' point, to move values between rows keyed by `id_coord` and raster cells.
#'
#' - `coords_grid()` builds the grid.
#' - `coords_cells()` finds the cell of every coordinate point in any raster `x`, projecting
#'   the points to the CRS of `x` if it differs; points outside it get `NA`.
#'   `extract()` reads rasters through it, see [terra_methods].
#' - `grid_values()` lays values given per coordinate point out over every cell of the grid,
#'   in terra's cell order; cells without a coordinate point, or without a value, are `NA`.
#' - `grid_to_rast()` does the same, but returns a single-layer raster.
#' - `rast_to_grid()` reads a raster on the grid back into one value per coordinate point.
#'
#' The cells are only meaningful for a regular grid of points: on any other set of points,
#' several points can fall into one cell.
#'
#' @param coords A [coords_t] (or `db$coords_minimal`): `id_coord`, `lon`, `lat` and an `epsg`
#'   attribute.
#' @param resolution Numeric scalar or `NULL`; the cell size in CRS units. `NULL` uses the
#'   `resolution` attribute of `coords`, or else the smallest distance among its first 1000
#'   points.
#' @param grid A list as returned by `coords_grid()`: `template`, an empty
#'   [terra::SpatRaster], and `cells`, a data.table with `id_coord` and `cell`.
#' @param x For `grid_values()` and `grid_to_rast()`, a data.table with `id_coord` and
#'   `value_col`; for `coords_cells()`, any [terra::SpatRaster]; for `rast_to_grid()`, a
#'   single-layer [terra::SpatRaster] on the grid.
#' @param value_col Character scalar, the column of `x` holding the values.
#'
#' @return `coords_grid()`: the grid, see `grid`. `coords_cells()`: a data.table with
#'   `id_coord` and `cell`. `grid_values()`: a vector of the type of
#'   `x[[value_col]]`, one element per cell. `grid_to_rast()`: a [terra::SpatRaster] with one
#'   layer named `value_col`. `rast_to_grid()`: a data.table with `id_coord` and `value`.
#'
#' @name coords_grid
#' @keywords internal
coords_grid <- function(coords, resolution = NULL) {
  if (is.null(resolution)) {
    resolution <- attr(coords, "resolution")
    if (is.null(resolution)) {
      # estimate from first 1000 points
      resolution <-
        coords[seq_len(min(1000L, nrow(coords))), .(lon, lat)] |>
        stats::dist() |> # lower triangular distance matrix
        min() # minimum distance
    }
  }

  template <- terra::rast(
    x = terra::ext(
      min(coords[["lon"]]) - resolution / 2,
      max(coords[["lon"]]) + resolution / 2,
      min(coords[["lat"]]) - resolution / 2,
      max(coords[["lat"]]) + resolution / 2
    ),
    crs = paste0("epsg:", attr(coords, "epsg")),
    resolution = resolution
  )

  list(template = template, cells = coords_cells(coords, template))
}

#' @rdname coords_grid
coords_cells <- function(coords, x) {
  xy <- as.matrix(coords[, .(lon, lat)])
  crs <- paste0("epsg:", attr(coords, "epsg"))
  if (!terra::same.crs(x, crs)) {
    xy <- terra::project(xy, from = crs, to = terra::crs(x))
  }
  data.table::data.table(
    id_coord = coords[["id_coord"]],
    cell = terra::cellFromXY(x, xy)
  )
}

#' @rdname coords_grid
grid_values <- function(grid, x, value_col) {
  # the cell of every coordinate point that carries a value
  valued_cells <- grid[["cells"]][
    x[, .(id_coord, value = .SD[[1L]]), .SDcols = value_col],
    on = "id_coord",
    nomatch = NULL
  ]
  # every cell of the raster, NA unless it holds such a point
  data.table::data.table(cell = seq_len(terra::ncell(grid[["template"]])))[
    valued_cells,
    on = "cell",
    value := i.value
  ][["value"]]
}

#' @rdname coords_grid
grid_to_rast <- function(grid, x, value_col) {
  terra::rast(grid[["template"]], vals = grid_values(grid, x, value_col)) |>
    stats::setNames(value_col)
}

#' @rdname coords_grid
rast_to_grid <- function(grid, x) {
  grid[["cells"]][, .(id_coord, value = terra::extract(x, cell)[[1L]])]
}
