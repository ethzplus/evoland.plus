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

- `rast(x, coords)` lays a table of values per coordinate point out on
  the grid of `coords`, one layer per combination of the other key
  columns, named after them (`id_run_0_id_period_1`) and ordered by
  them:

  - [lulc_data_t](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_data_t.md):
    one layer of `id_lulc` per run and period;

  - [pred_data_t](https://ethzplus.github.io/evoland.plus/dev/reference/pred_data_t.md):
    one layer of `value` per run, period and predictor;

  - [trans_pot_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_pot_t.md):
    one layer of `value` per run, posterior period and transition.

Other tables keyed by `id_coord` become rasters through terra's own
method for data.frames: join them to the coordinates and keep `lon`,
`lat` and one column per layer, then call
`terra::rast(type = "xyz", crs = ...)`.

## Usage

``` r
# S4 method for class 'SpatRaster,coords_t'
extract(x, y, ..., na_omit = TRUE)

# S4 method for class 'SpatVector,coords_t'
extract(x, y, ..., na_omit = TRUE)

# S4 method for class 'lulc_data_t'
rast(x, coords, ...)

# S4 method for class 'pred_data_t'
rast(x, coords, ...)

# S4 method for class 'trans_pot_t'
rast(x, coords, ...)
```

## Arguments

- x:

  A
  [terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  or
  [terra::SpatVector](https://rspatial.github.io/terra/reference/SpatVector-class.html)
  to extract from; for `rast()`, an
  [lulc_data_t](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_data_t.md),
  [pred_data_t](https://ethzplus.github.io/evoland.plus/dev/reference/pred_data_t.md)
  or
  [trans_pot_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_pot_t.md).

- y, coords:

  A
  [coords_t](https://ethzplus.github.io/evoland.plus/dev/reference/coords_t.md)
  with its `epsg` attribute, such as `db$coords_t`. A plain data.table
  of coordinates goes to terra's own method; convert it with
  [`as_coords_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/coords_t.md).
  Selecting rows with `[` keeps both class and attribute; selecting
  columns keeps the class but drops the attribute.

- ...:

  Not used.

- na_omit:

  Logical, whether to omit rows with `NA` values from the output.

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
```
