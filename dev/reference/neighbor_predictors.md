# Neighbor Predictors

A *neighbor predictor* counts the points of one land use within a
distance interval around each coordinate point in the anterior period.
Example: "12 points between 100 and 500 m distance to this coordinate
point are of class forest". The counts are not stored but are computed
when the predictors are read via
[`pred_wide_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/pred_wide_v.md).

## Usage

``` r
add_predictor_neighbors(db, distance_breaks = c(0, 100, 500, 1000))

neighbor_counts_v(db, id_period, id_run = 0L)
```

## Arguments

- db:

  An
  [evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  instance

- distance_breaks:

  Increasing, non-negative numeric vector of at least two distances, in
  the unit of the coordinates

- id_period:

  Integer period ID of the LULC data to count in

- id_run:

  Integer, the run whose LULC data is counted, through its lineage

## Details

A neighbor predictor is defined in
[pred_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/pred_meta_t.md)
as a row whose `neighbor_relation` holds

- `id_lulc`: the land use class counted;

- `distance_min`, `distance_max`: the bounds of the distance interval,
  in the unit of the coordinates.

A point at euclidean distance `d` counts if
`distance_min < d <= distance_max`, so distinct points with the same
coordinates are never counted, just as a point is not its own neighbor.
The points need not lie on a regular grid.

Training caches neighbor counts for each run x period x anterior land
use class on
[evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md).
Prediction reads every viable transition at once without caching.

## Functions

- `add_predictor_neighbors()`: Register in `pred_meta_t` one neighbor
  predictor per land use class in `lulc_meta_t` and interval
  `(b_k, b_k+1]` between consecutive `distance_breaks`, named e.g.
  `id_lulc_1_dist_100_500`. Predictors that exist already, by name, keep
  their `id_pred`.

- `neighbor_counts_v()`: The counts of the neighbor predictors in the
  LULC data of a period, in the shape of
  [pred_data_t](https://ethzplus.github.io/evoland.plus/dev/reference/pred_data_t.md):
  for export, as they are not stored. A coordinate point without a
  neighbor of the counted class in the interval has no row, its count is
  0.
