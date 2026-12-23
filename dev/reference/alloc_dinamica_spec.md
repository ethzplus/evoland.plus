# Dinamica EGO allocator

Allocation with [Dinamica EGO](https://dinamicaego.com/)'s expander and
patcher (`AllocateTransitions`), run as an external program, see the
`install-dinamica` vignette. Each period's inputs are written to a
working directory: the anterior land use, one probability raster per
viable transition (the adjusted potentials), the cells to change per
transition, and the patch parameters from `alloc_params_t`
(`mean_patch_size`, `patch_size_variance`, `patch_elongation`). The
elongation is converted to Dinamica's isometry parameter by the curve in
Mazy (2022), fig. 3.10.

Dinamica works on the same demand in whole cells as the other
allocators, see
[`allocate()`](https://ethzplus.github.io/evoland.plus/dev/reference/allocate.md).
`frac_expander` splits it into the cells the expander changes at the
edges of existing patches and those the patcher changes in new patches.
The patcher also takes the cells the expander could not place. The
package computes this split itself, because Dinamica's own split rounds
both parts down and loses a cell.

The demand of each transition is met unless transitions out of the same
class compete for few cells. Dinamica starts the patches of a transition
from its cells of highest potential, ten times as many as it changes. If
other transitions have taken these cells, the transition falls short.

A transition without a mean patch size, or with 0 or less, gets patches
of one cell; one without a variance, patches of exactly its mean size,
as in
[`alloc_clumpy_spec()`](https://ethzplus.github.io/evoland.plus/dev/reference/alloc_clumpy_spec.md).
One without an elongation gets an isometry of 1, the middle of
Dinamica's range from 0 to 2; one without a `frac_expander` changes in
new patches only.

[`check_dinamica()`](https://ethzplus.github.io/evoland.plus/dev/reference/util_dinamica.md)
runs before anything is predicted or written.

Dinamica draws its own random seed, so its realizations cannot be
replayed (see ethzplus/evoland.plus#104). DinamicaConsole cannot be
given a seed value; its only seed option, `-predefined-seed`, makes it
use a built-in seed instead of a time-based one. Together with running
single-threaded (`-processors=1`, `-disable-parallel-functors`,
`-disable-parallel-map-load`, `-disable-parallel-steps`), it still does
not make a run reproducible: as of Dinamica 8.14.1, the same inputs give
a different allocation on each run. evoland.plus does not pass these
options.

## Usage

``` r
alloc_dinamica_spec(work_dir = NULL, keep_intermediate = FALSE)
```

## Arguments

- work_dir:

  Character or `NULL`; directory under which each period gets its own
  working directory, `run_<id_run>_period_<id_period_post>`. `NULL`
  (default) uses a temporary directory.

- keep_intermediate:

  Logical; keep the working directories after each period (default
  `FALSE`, remove them).

## Value

An allocator specification for
[`allocate()`](https://ethzplus.github.io/evoland.plus/dev/reference/allocate.md).

## References

Mazy, 2022 (<https://theses.hal.science/tel-04382012v1>), Ch. 3.
