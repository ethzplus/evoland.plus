# Neighbor Predictors

A *neighbor predictor* counts, around each coordinate point, the points
of one land use class within a distance interval, in the LULC data of
the anterior period, e.g. "12 points at 100 to 500 m are forest". The
counts are not stored: they are computed wherever the predictors are
used
([`pred_wide_train_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/pred_data_t.md),
[`pred_wide_predict_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/pred_data_t.md)),
so they follow the LULC data of every period a run allocates.

## Usage

``` r
add_predictor_neighbors(self, distance_breaks = c(0, 100, 500, 1000))

neighbor_counts_v(self, id_period, id_run = 0L)
```

## Arguments

- self:

  An
  [evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  object

- distance_breaks:

  Increasing, non-negative numeric vector of at least two distances, in
  the unit of the coordinates

- id_period:

  Integer period ID of the LULC data to count in

- id_run:

  Integer, the run whose LULC data is counted, through its lineage

## Details

A neighbor predictor is a row of
[pred_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/pred_meta_t.md)
whose `neighbor_relation` holds

- `id_lulc`: the land use class counted;

- `distance_min`, `distance_max`: the bounds of the distance interval,
  in the unit of the coordinates.

A point at euclidean distance `d` counts if
`distance_min < d <= distance_max`, so distinct points with the same
coordinates are never counted, just as a point is not its own neighbor.
The points need not lie on a regular grid.

Training counts on the same LULC data for every transition. An
[evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
object therefore keeps the counts of each run and anterior period it has
trained on, one integer per coordinate point and neighbor predictor,
until the next write to the database.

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
