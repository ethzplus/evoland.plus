# Count neighbors by land use class and distance interval

For each origin and relation, counts the points of the relation's class
`id_lulc` at a euclidean distance `d` with
`distance_min < d <= distance_max`. Since `distance_min >= 0`, no point
counts as its own neighbor, nor do distinct points with the same
coordinates. The points are sorted into a grid of cells a quarter of the
largest `distance_max` wide, so the cost grows with the number of points
within reach of the origins, and the points need not lie on a regular
grid.

## Usage

``` r
neighbor_counts_cpp(points, origins, relations)
```

## Arguments

- points:

  Data frame with `lon`, `lat` and `id_lulc` (`NA` for no class) of
  every point that may be counted

- origins:

  Data frame with `lon` and `lat` of the points to count around

- relations:

  Data frame with `id_lulc`, `distance_min` and `distance_max` (in the
  unit of the coordinates, `0 <= distance_min < distance_max`)

## Value

List of integer vectors, one per relation, with the count around each
origin
