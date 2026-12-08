# CLUMPY Allocator

Allocates land use change stochastically and without bias, after Mazy
(2022, Ch. 3) and Mazy & Longaretti (2023), reimplemented in C++ from
[CLUMPY](https://github.com/mmyrte/clumpy). Each allocation is one
random realisation: over many realisations, e.g. runs that differ only
in their seed, every cell changes as often as its transition potential
prescribes. A single realisation is one plausible map, not the most
likely one;
[`alloc_greedy_spec()`](https://ethzplus.github.io/evoland.plus/dev/reference/alloc_greedy_spec.md)
puts change on the highest potentials instead.

## Usage

``` r
alloc_clumpy_spec(
  area_dist = c("lognormal", "normal"),
  avoid_aggregation = TRUE,
  batch_size = 0L,
  default_elongation = 0.5,
  n_bins = 100L
)
```

## Arguments

- area_dist:

  Character; the distribution of patch areas, `"lognormal"` (default) or
  `"normal"`, with the mean and variance of the transition. Areas are
  rounded to whole cells and are at least one cell. The normal is raised
  to one cell where it draws less, which raises the mean area where the
  variance is large relative to the mean; the log-normal keeps the mean,
  up to rounding. Ignored for uSAM.

- avoid_aggregation:

  Logical. If `TRUE` (default), patches of one transition from the same
  period never touch: a patch that would touch another one, or that
  cannot reach its area, fails and changes nothing. The patches then
  have the prescribed distributions of size and elongation, but where
  cells of high potential are dense relative to the quantity of change,
  part of the change moves to cells of lower potential (see Warnings).
  If `FALSE`, patches may merge: change follows the potentials more
  closely, but merged patches are larger and shaped differently than
  prescribed. Either way, patches may grow next to land that had the
  target class before the period. Ignored for uSAM.

- batch_size:

  Integer; how many patches uPAM grows before it updates the
  probabilities of the cells left. All values are unbiased; the fewer
  patches share an update, the closer a single realisation comes to the
  potentials in every range of potential, at the cost of more passes
  over the cells. `0` (default) grows as many patches per update as 1 %
  of the cells of the anterior class, so that large maps take few
  passes; `1` updates after every patch, the slowest; a negative value
  grows all patches drawn in one pass, the fastest. Ignored for uSAM.

- default_elongation:

  Numeric in \[0, 1\]; the elongation of the patches of transitions
  whose `patch_elongation` is missing (0 compact, 1 linear). Ignored for
  uSAM.

- n_bins:

  Integer \>= 1; uPAM groups the cells of an anterior class by their
  potentials into at most this many bins (default 100) to update their
  probabilities as cells change. Fewer bins update more coarsely. A bin
  must expect at least ten patches, so a small quantity of change uses
  fewer bins than this. Ignored for uSAM.

## Value

An allocator specification for
[`allocate()`](https://ethzplus.github.io/evoland.plus/dev/reference/allocate.md).

## Methods

The method is chosen per period from the patch parameters in
`alloc_params_t`:

- **uSAM** (unbiased simple allocation method) where every transition
  changes single cells, with a `mean_patch_size` of 1 and a
  `patch_size_variance` of 0 or missing. Every cell of an anterior class
  changes with its potential. The quantity of change,
  `round(rate * n_anterior)` cells (see
  [`allocate()`](https://ethzplus.github.io/evoland.plus/dev/reference/allocate.md)),
  is met on average: the number of changed cells varies between
  realisations.

- **uPAM** (unbiased patch allocation method) otherwise. Change is
  allocated in patches, each grown from a starting cell drawn at random
  in proportion to the potentials, until each transition's quantity of
  change is reached. The changed cells reach it and exceed it by less
  than one patch, or fall short where no cell left can form a patch.

## Patches

uPAM reads the patch parameters of each transition from
`alloc_params_t`: `mean_patch_size` and `patch_size_variance` give the
distribution of patch areas in cells (see `area_dist`), and
`patch_elongation` the shape that patches grow towards, from 0 (compact)
to 1 (linear). A transition without a mean patch size gets patches of
one cell; one without a variance, patches of exactly its mean size; one
without an elongation, `default_elongation`.

The starting cells follow the potentials; the other cells of a patch are
chosen among its neighbors by potential and shape. The changed cells as
a whole therefore follow the potentials only where these vary little
over the extent of a patch. Where potentials vary from cell to cell and
change is to follow them cell by cell, use patches of one cell (uSAM).

## Warnings

At most one warning per period:

- "the transition probabilities of N cell draws summed above 1" (uSAM):
  for these cells, the potentials of the transitions from their class
  sum to more than 1. They were scaled to sum to 1, so these transitions
  change fewer cells than their potentials prescribe. Check the rates
  and the potentials, see
  [`adjusted_trans_pot_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db_views.md).

- "uPAM: up to N cells of expected change moved to cells of other
  potentials": the cells where this change was expected had all changed
  already or were blocked by patches that failed, so it was placed on
  the other cells of the transition, in proportion to their potentials.
  This happens where cells of high potential are dense relative to the
  quantity of change, mostly with `avoid_aggregation`. The larger N is
  relative to the quantity of change, the more change is displaced
  towards lower potentials; `avoid_aggregation = FALSE` or smaller
  patches reduce it.

- "uPAM: the quota was not met by N cells": no cell left with a
  potential could form a patch, so fewer cells changed than demanded.
  Check that the potentials of the transition cover enough cells for its
  quantity of change and patch size.

## Reproducibility

The allocator draws only from R's random number generator, so a seed set
with [`set.seed()`](https://rdrr.io/r/base/Random.html), or a run's
`rng_seed` (see
[`allocate()`](https://ethzplus.github.io/evoland.plus/dev/reference/allocate.md)),
replays a realisation.

## References

Mazy, 2022 (<https://theses.hal.science/tel-04382012v1>), Ch. 3.

Mazy, F.-R., Longaretti, P.-Y., 2023. Towards a generic theoretical
framework for pattern-based LUCC modeling. Environmental Modelling &
Software 166, 105706.
[doi:10.1016/j.envsoft.2023.105706](https://doi.org/10.1016/j.envsoft.2023.105706)
