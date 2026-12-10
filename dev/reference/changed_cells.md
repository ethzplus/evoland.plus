# Where land use changed between two rasters

Where land use changed between two rasters

## Usage

``` r
changed_cells(initial, final, from_class = NULL, to_class = NULL)
```

## Arguments

- initial, final:

  SpatRasters of land use on the same grid

- from_class, to_class:

  Integer, optional: only count this transition. Give both or neither.

## Value

Logical SpatRaster: `TRUE` where the land use changed (from `from_class`
to `to_class`, if given), `FALSE` where it did not, `NA` where either
raster is `NA`.
