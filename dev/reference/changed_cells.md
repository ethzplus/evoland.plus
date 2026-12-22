# Where a transition happened between two rasters

Where a transition happened between two rasters

## Usage

``` r
changed_cells(initial, final, from_class, to_class)
```

## Arguments

- initial, final:

  SpatRasters of land use on the same grid

- from_class, to_class:

  Integer, the classes before and after the transition

## Value

Logical SpatRaster: `TRUE` where the land use changed from `from_class`
to `to_class`, otherwise `FALSE`, or possibly `NA` where either raster
is `NA`.
