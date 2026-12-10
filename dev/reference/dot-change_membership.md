# Distance-decayed membership in a change

Distance-decayed membership in a change

## Usage

``` r
.change_membership(change, weight_matrix)
```

## Arguments

- change:

  Logical SpatRaster, `TRUE` where the change happened, see
  [`changed_cells()`](https://ethzplus.github.io/evoland.plus/dev/reference/changed_cells.md)

- weight_matrix:

  Matrix of distance weights, see
  [`.build_weight_matrix()`](https://ethzplus.github.io/evoland.plus/dev/reference/dot-build_weight_matrix.md)

## Value

SpatRaster with, for every cell, the weight of the nearest change within
the window (0 if there is none)
