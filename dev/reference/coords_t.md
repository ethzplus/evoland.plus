# Coordinate Tables

Create and validate `coords_t` objects, describing the base set of
coordinate points upon which your land use model is intended to run.
Because the coordinates are declared as points, you can describe sparse
domains (e.g. following polity boundaries) or with arbitrary
distribution (e.g. square, hexagonal, voronoi, polygon tessellations).

## Usage

``` r
as_coords_t(x, ...)

# S3 method for class 'SpatRaster'
as_coords_t(x, ...)

# S3 method for class 'coords_t'
print(x, nrow = 10, ...)
```

## Arguments

- x:

  A table that can be coerced to a valid `coords_t` object, or a
  [terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  whose cell centers become the coordinate points.

- ...:

  For `as_coords_t()`, passed on to its methods; for
  [`print()`](https://rdrr.io/r/base/print.html), passed to
  [data.table::print.data.table](https://rdrr.io/pkg/data.table/man/print.data.table.html)

- nrow:

  see
  [data.table::print.data.table](https://rdrr.io/pkg/data.table/man/print.data.table.html)

## Value

A data.table of class "coords_t" with columns:

- `id_coord`: Unique ID for each coordinate point

- `lon`: Longitude/x coordinate, in the unit of the CRS

- `lat`: Latitude/y coordinate, in the unit of the CRS

## Details

`as_coords_t()` casts and validates a table. For a
[terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
with an EPSG CRS, it returns one coordinate point per cell, numbered row
by row from the top left; the raster's values are ignored.

## Examples

``` r
# a square grid of 100 m cells
terra::rast(
  terra::ext(2697000, 2698000, 1252000, 1253000),
  resolution = 100,
  crs = "EPSG:2056"
) |>
  as_coords_t()
#> Coordinate Table
#> longitude (x) range: [2697050, 2697950]
#> latitude  (y) range: [1252050, 1252950]
#> Key: <id_coord>
#>      id_coord     lon     lat
#>         <int>   <num>   <num>
#>   1:        1 2697050 1252950
#>   2:        2 2697150 1252950
#>   3:        3 2697250 1252950
#>   4:        4 2697350 1252950
#>   5:        5 2697450 1252950
#>  ---                         
#>  96:       96 2697550 1252050
#>  97:       97 2697650 1252050
#>  98:       98 2697750 1252050
#>  99:       99 2697850 1252050
#> 100:      100 2697950 1252050
```
