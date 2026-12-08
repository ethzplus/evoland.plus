# Create Allocation Parameters Table

Creates an alloc_params_t table for storing allocation parameters for
each transition and run. This function creates an empty table with the
proper structure for storing allocation parameters.

## Usage

``` r
as_alloc_params_t(x)

# S3 method for class 'alloc_params_t'
print(x, nrow = 10, ...)

isometry_from_elongation(
  elongation,
  curve = data.frame(isometry = c(0, 0.25, 0.5, 0.75, 1, 1.2, 1.5, 2), elongation =
    c(0.34, 0.334, 0.333, 0.328, 0.32, 0.172, 0.171, 0.17)),
  clamp = TRUE
)

compute_alloc_params_single(lulc_ant, lulc_post, id_lulc_ant, id_lulc_post)

create_alloc_params_t(self, id_period_post = NULL, id_run = 0L)
```

## Arguments

- x:

  A list or data.frame coercible to a data.table

- nrow:

  see
  [data.table::print.data.table](https://rdrr.io/pkg/data.table/man/print.data.table.html)

- ...:

  passed to
  [data.table::print.data.table](https://rdrr.io/pkg/data.table/man/print.data.table.html)

- elongation:

  Numeric vector of elongation values

- curve:

  Data frame with columns `isometry` and `elongation` defining the
  mapping curve

- clamp:

  Logical, whether to clamp values outside the curve range to min/max or
  to return NA

- lulc_ant:

  SpatRast with LULC data for the anterior (earlier) period

- lulc_post:

  SpatRast with LULC data for the posterior (later) period

- id_lulc_ant:

  Integer ID of the anterior LULC class

- id_lulc_post:

  Integer ID of the posterior LULC class

- self:

  [evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  instance to query

- id_period_post:

  Optional integer vector of posterior period IDs; only the period pairs
  ending in these periods are estimated from, e.g. to hold out the last
  observed transition for a backcast. `NULL` (default) uses every
  observed pair.

- id_run:

  Integer; the run whose land use the parameters are estimated from,
  through its lineage, and whose `id_run` they carry.

## Value

A data.table of class "alloc_params_t" with columns:

- `id_run`: Foreign key to
  [runs_t](https://ethzplus.github.io/evoland.plus/dev/reference/runs_t.md)

- `id_trans`: Foreign key to
  [trans_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_meta_t.md)

- `mean_patch_size`: Mean area of new patches (in cell units); a patch
  is a set of cells connected by their edges (rook adjacency)

- `patch_size_variance`: Variance of patch area (in cell units)

- `patch_elongation`: Mean patch elongation,
  `1 - sqrt(lambda_2 / lambda_1)` from the eigenvalues of the patch's
  covariance, from 0 (isometric) to 1 (linear); the raw shape summary
  from
  [`calculate_class_stats_cpp()`](https://ethzplus.github.io/evoland.plus/dev/reference/calculate_class_stats_cpp.md)

- `patch_isometry`: Dinamica-specific isometry parameter derived from
  `patch_elongation` via `isometry_from_elongation()`

- `frac_expander`: Fraction of transition cells adjacent to existing
  patches, in \[0, 1\]

- `frac_patcher`: Fraction of transition cells forming new patches, in
  \[0, 1\]

A named list with allocation parameters:

- mean_patch_size: Mean area of patches (cell units)

- patch_size_variance: Variance of patch area (cell units)

- patch_elongation: Mean patch elongation (raw, range 0–1)

- patch_isometry: Dinamica isometry derived from elongation

- frac_expander: Fraction of transition cells adjacent to old patches in
  \[0, 1\]

- frac_patcher: Fraction of transition cells forming new patches in \[0,
  1\]

## Methods (by generic)

- `print(alloc_params_t)`: Print a alloc_params_t object, passing params
  to data.table print

## Functions

- `isometry_from_elongation()`: Map patch elongation to Dinamica
  "isometry" patcher parameter, c.f. fig. 3.10 in Mazy, 2022
  https://theses.hal.science/tel-04382012v1

- `compute_alloc_params_single()`: Compute allocation parameters for a
  single transition and period pair. This is an internal function used
  by `create_alloc_params_t`.

- `create_alloc_params_t()`: Estimate allocation parameters for each
  viable transition from the observed periods, averaged across period
  pairs, and return them for `id_run`. Only the best estimate is
  returned: how to perturb it, e.g. to probe the sensitivity of an
  allocation to patch geometry, is left to the caller, who writes the
  perturbed sets onto runs of their own.
