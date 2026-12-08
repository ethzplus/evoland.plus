# Joint bins of the uPAM urns (C++)

The urns of
[`allocate_clumpy_cpp()`](https://ethzplus.github.io/evoland.plus/dev/reference/allocate_clumpy_cpp.md)
for one anterior class: applies a sequence of allocated patches and then
of removals from the pool, moves the expected counts that bins can no
longer hold, and returns what the next MuST pass would see.

## Usage

``` r
urn_bins_cpp(
  potential,
  quota,
  n_bins,
  min_expected,
  pivot,
  trans,
  size,
  removed,
  allocated_to,
  area_mean
)
```

## Arguments

- potential:

  NumericMatrix (cells x transitions) of the potentials of the cells of
  the anterior class, finite and 0 or more.

- quota:

  NumericVector (per transition) of the cells to allocate.

- n_bins:

  Maximum number of joint bins.

- min_expected:

  NumericVector (per transition) of the cells a bin must expect;
  [`allocate_clumpy_cpp()`](https://ethzplus.github.io/evoland.plus/dev/reference/allocate_clumpy_cpp.md)
  uses ten patches.

- pivot, trans, size:

  IntegerVectors of equal length: 1-based cells used as pivots of
  allocated patches, the 1-based transition (column of `potential`) of
  each patch, and its size, in cells.

- removed, allocated_to:

  IntegerVectors of equal length: 1-based cells that leave the pool, and
  the 1-based transition each was allocated to, 0 for a cell of a failed
  patch.

- area_mean:

  NumericVector (per transition) of the mean patch area, cells, above 0.

## Value

List with `leaf` (1-based joint bin of each cell, 0 for a cell without
potential), `bin` (integer matrix like `potential`: 1-based bin of each
cell for each transition, 0 where it has no potential), `probability`
(matrix like `potential`: the pivot probability, 0 for a cell out of the
pool), `expected` (list per transition of the remaining expected count
of each bin) and `moved` (the expected count that left bins over
capacity, cells).
