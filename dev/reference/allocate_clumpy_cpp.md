# Run the CLUMPY allocation routine (C++)

Allocates LULC change for a single period. See the header of
`src/alloc_clumpy.cpp` for the uSAM and uPAM methods and the meaning of
`avoid_aggregation` and `area_dist`. The anterior reference is
snapshotted internally from `landscape`, so a cell is eligible as a
pivot only while it still equals its original source class (prevents a
cell changing twice in one time step).

## Usage

``` r
allocate_clumpy_cpp(
  landscape,
  nrow,
  ncol,
  transitions,
  potentials,
  method,
  area_dist,
  avoid_aggregation,
  batch_size,
  n_bins
)
```

## Arguments

- landscape:

  IntegerVector of the anterior LULC state (row-major, 1-based class
  ids, NA_INTEGER for no-data). Not modified; a copy is returned with
  the allocated changes applied.

- nrow, ncol:

  Raster dimensions.

- transitions:

  Data frame, one row per transition, sorted by `id_trans`: `id_trans`,
  `id_lulc_anterior`, `id_lulc_posterior`, `quota` (integer, cells to
  allocate, 0 or more; uPAM only), `mean_patch_size` (finite, above 0),
  `patch_size_variance` (finite, 0 or more) and `patch_elongation`
  (finite, in \[0, 1\] to be meaningful).

- potentials:

  Data frame of the transition potentials in long form, sorted by
  `id_trans` and `cell`: `id_trans` (integer, of `transitions`), `cell`
  (integer, 1-based raster cell) and `value` (double, finite, above 0).
  A cell without a row has no potential. Read in place, not copied.

- method:

  `"uSAM"` (mono-pixel single pass) or `"uPAM"` (iterative, quota).

- area_dist:

  Patch-area distribution, `"lognormal"` or `"normal"`.

- avoid_aggregation:

  uPAM only: if TRUE, patches that would touch another patch of their
  transition from this period, or cannot reach their area, fail and
  allocate nothing; if FALSE, they may merge, and a patch that runs out
  of cells is kept as grown.

- batch_size:

  uPAM only: pivots attempted per MuST pass, between two updates of the
  probabilities. `> 0` is an explicit cap (1 = strict uPAM); `< 0`
  processes all candidates of a pass; `0` auto-scales to ~1% of each
  class's pool (bounds the number of MuST passes on large rasters).

- n_bins:

  uPAM only: maximum number of joint bins of potential per anterior
  class for the update of the probabilities (\>= 1); fewer where the
  quotas allow fewer than ten patches per bin.

## Value

IntegerVector (length n_cells) of the posterior LULC state. One warning
at most: for uSAM, the number of cells whose potentials summed above 1
(rescaled to sum to 1 for their draw) and the largest sum; for uPAM, the
expected change moved to cells of other potentials, because the cells of
its own had all been allocated or had failed in patch attempts, and the
quota left unallocated.
