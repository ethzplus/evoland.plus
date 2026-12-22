# Create Allocation Parameters Table

Creates an alloc_params_t table for storing allocation parameters for
each transition and run. `as_alloc_params_t()` coerces `x` to an
`alloc_params_t`, or returns an empty one if `x` is missing.

## Usage

``` r
as_alloc_params_t(x)

# S3 method for class 'alloc_params_t'
print(x, nrow = 10, ...)

derive_alloc_params_t(db, id_period_post = NULL, id_run = 0L)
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

- db:

  An
  [evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  instance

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

- `frac_expander`: Fraction of transition cells that touch a patch of
  the posterior class from before the transition, by an edge or a
  corner, in \[0, 1\]; the others form new patches

## Methods (by generic)

- `print(alloc_params_t)`: Print a alloc_params_t object, passing params
  to data.table print

## Functions

- `derive_alloc_params_t()`: Estimate allocation parameters for each
  viable transition from the observed periods, averaged across period
  pairs, and return them for `id_run`. A transition's average leaves out
  the period pairs in which it was not observed; a transition observed
  in none of them gets `NA` for all parameters, which
  [`alloc_clumpy_spec()`](https://ethzplus.github.io/evoland.plus/dev/reference/alloc_clumpy_spec.md)
  and
  [`alloc_dinamica_spec()`](https://ethzplus.github.io/evoland.plus/dev/reference/alloc_dinamica_spec.md)
  replace with defaults. Only the best estimate is returned: how to
  perturb it, e.g. to probe the sensitivity of an allocation to patch
  geometry, is left to the caller, who writes the perturbed sets onto
  runs of their own.
