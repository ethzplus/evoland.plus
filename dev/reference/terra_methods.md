# Convert between tables and terra objects

Methods for terra's generics that move values between rasters or vectors
and the tables of evoland.plus, whose rows refer to coordinate points by
`id_coord`:

- `extract(x, y)` reads the values of a raster or vector `x` at the
  coordinate points of a
  [coords_t](https://ethzplus.github.io/evoland.plus/dev/reference/coords_t.md)
  `y`, without resampling: from the raster cell, or the geometry, that
  contains each point. It returns a long data.table with `id_coord`,
  `layer` (for a raster) or `attribute` (for a vector), and `value`.

- `rast(x, coords)` lays a table with `id_coord` out on the grid of
  `coords`: one layer of `value_col` per combination of `layer_cols`,
  named after them (`id_run_0_id_period_1`) and ordered by them. Without
  layer columns, the single layer is named after `value_col`.
  [lulc_data_t](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_data_t.md),
  [pred_data_t](https://ethzplus.github.io/evoland.plus/dev/reference/pred_data_t.md)
  and
  [trans_pot_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_pot_t.md)
  take their metadata as `meta`:

  - [lulc_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_meta_t.md)
    sets the land use classes as the categories of every layer;

  - [pred_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/pred_meta_t.md)
    names the layers after the predictors, `pred_<label>`, in place of
    `id_pred_<id>`;

  - [trans_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_meta_t.md)
    names the layers after the anterior and posterior classes,
    `id_lulc_anterior_<id>_id_lulc_posterior_<id>`, in place of
    `id_trans_<id>`.

## Usage

``` r
# S4 method for class 'SpatRaster,coords_t'
extract(x, y, ..., na_omit = TRUE)

# S4 method for class 'SpatVector,coords_t'
extract(x, y, ..., na_omit = TRUE)

# S4 method for class 'ducklake_db_t'
rast(x, coords, value_col = NULL, layer_cols = NULL, ...)

# S4 method for class 'lulc_data_t'
rast(x, coords, meta = NULL, label_col = "pretty_name", ...)

# S4 method for class 'pred_data_t'
rast(x, coords, meta = NULL, label_col = "pretty_name", ...)

# S4 method for class 'trans_pot_t'
rast(x, coords, meta = NULL, ...)
```

## Arguments

- x:

  A
  [terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  or
  [terra::SpatVector](https://rspatial.github.io/terra/reference/SpatVector-class.html)
  to extract from; for `rast()`, a table with `id_coord` and the class
  `ducklake_db_t`, such as
  [lulc_data_t](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_data_t.md),
  or any data.table passed through
  [`as_ducklake_db_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/as_ducklake_db_t.md).

- y, coords:

  A
  [coords_t](https://ethzplus.github.io/evoland.plus/dev/reference/coords_t.md)
  with its `epsg` attribute, such as `db$coords_t`. A plain data.table
  of coordinates goes to terra's own method; convert it with
  [`as_coords_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/coords_t.md).
  Selecting rows with `[` keeps both class and attribute; selecting
  columns keeps the class but drops the attribute.

- ...:

  For `rast()` on
  [lulc_data_t](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_data_t.md),
  [pred_data_t](https://ethzplus.github.io/evoland.plus/dev/reference/pred_data_t.md)
  and
  [trans_pot_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_pot_t.md),
  passed on to the method for any table; otherwise not used.

- na_omit:

  Logical, whether to omit rows with `NA` values from the output.

- value_col:

  Character scalar, the column holding the values. By default, the one
  column of `x` that is neither `id_coord` nor in `layer_cols`.

- layer_cols:

  Character vector, the columns whose combinations make up the layers.
  By default, the key columns of `x` other than `id_coord`;
  [`character()`](https://rdrr.io/r/base/character.html) makes one
  layer.

- meta:

  The metadata of `x`: a
  [lulc_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_meta_t.md),
  [pred_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/pred_meta_t.md)
  or
  [trans_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_meta_t.md).
  `NULL` leaves the layers as they are without it. For
  [pred_data_t](https://ethzplus.github.io/evoland.plus/dev/reference/pred_data_t.md)
  and
  [trans_pot_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_pot_t.md),
  `meta` cannot be combined with `value_col` or `layer_cols`.

- label_col:

  Character scalar, the column of a
  [lulc_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_meta_t.md)
  or
  [pred_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/pred_meta_t.md)
  that labels the classes or predictors: `"pretty_name"` (default) or
  `"name"`. Where it is `NA`, `name` is used.

## Value

`extract()`: a data.table, see above. `rast()`: a
[terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html).

## Examples

``` r
grid <- terra::rast(terra::ext(0, 300, 0, 300), resolution = 100, crs = "EPSG:2056")
coords <- as_coords_t(grid)
terra::values(grid) <- 1:9
terra::extract(grid, coords)
#>    id_coord  layer value
#>       <int> <fctr> <int>
#> 1:        1  lyr.1     1
#> 2:        2  lyr.1     2
#> 3:        3  lyr.1     3
#> 4:        4  lyr.1     4
#> 5:        5  lyr.1     5
#> 6:        6  lyr.1     6
#> 7:        7  lyr.1     7
#> 8:        8  lyr.1     8
#> 9:        9  lyr.1     9

lulc <- as_lulc_data_t(coords[, .(id_run = 0L, id_coord, id_lulc = 1L, id_period = 1L)])
terra::rast(lulc, coords = coords)
#> class       : SpatRaster
#> size        : 3, 3, 1  (nrow, ncol, nlyr)
#> resolution  : 100, 100  (x, y)
#> extent      : 0, 300, 0, 300  (xmin, xmax, ymin, ymax)
#> coord. ref. : CH1903+ / LV95 (EPSG:2056)
#> source(s)   : memory
#> name        : id_run_0_id_period_1
#> min value   :                    1
#> max value   :                    1
terra::rast(lulc, coords = coords, meta = as_lulc_meta_t(list(forest = list())))
#> class       : SpatRaster
#> size        : 3, 3, 1  (nrow, ncol, nlyr)
#> resolution  : 100, 100  (x, y)
#> extent      : 0, 300, 0, 300  (xmin, xmax, ymin, ymax)
#> coord. ref. : CH1903+ / LV95 (EPSG:2056)
#> source(s)   : memory
#> categories  : label
#> name        : id_run_0_id_period_1
#> min value   :               forest
#> max value   :               forest
```
