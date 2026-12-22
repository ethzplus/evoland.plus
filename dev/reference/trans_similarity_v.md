# Fuzzy similarity of simulated and observed transitions

Implements the "similarity of differences" approach from Dinamica EGO
(Soares-Filho et al. 2009), after the fuzzy set comparison of Hagen
(2003): for each transition, how closely the cells a simulated run
changed match the cells observed to change, tolerating change placed
near, rather than exactly on, the observed change.

## Usage

``` r
trans_similarity_v(
  db,
  id_period_anterior,
  id_period_post,
  id_run_reference,
  id_run_simulated,
  window_size = 11L,
  use_exp_decay = TRUE,
  decay_divisor = 2
)
```

## Arguments

- db:

  An
  [evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  instance

- id_period_anterior:

  Integer, the period the change starts from

- id_period_post:

  Integer, the period of the observed and simulated land use

- id_run_reference:

  Integer, run holding the observed land use of both periods; its viable
  transitions are compared

- id_run_simulated:

  Integer vector, runs holding the simulated land use of
  `id_period_post`

- window_size:

  Integer, size of the moving window in cells (must be odd). Default 11.
  It must not exceed twice the number of rows or columns of the grid.

- use_exp_decay:

  Logical, use exponential decay? Default TRUE.

- decay_divisor:

  Numeric, attenuation factor. Default 2.

## Value

A
[`data.table::data.table()`](https://rdrr.io/pkg/data.table/man/data.table.html)
with one row per simulated `id_run` and viable transition: `id_trans`,
`id_lulc_anterior`, `id_lulc_posterior`, `n_observed` and `n_simulated`
(the cells that changed), `similarity` (the minimum of the two
directions; `NA` if the transition happened in neither),
`similarity_observed_to_simulated` and
`similarity_simulated_to_observed` (the mean membership of the changed
cells of one in the change of the other).

## Details

The land use of every run is read through its lineage. A simulated run
without LULC data of its own for `id_period_post` inherits its parent's.
If that is the observed land use, the run scores as perfect.

Land use is laid out on the grid of
[coords_t](https://ethzplus.github.io/evoland.plus/dev/reference/coords_t.md),
and each period reduced to the cells where the transition happened. For
each cell that changed in one period, its membership in the other's
change is the distance decay to the nearest cell that changed there,
within the window: 1 for a change in the same cell,
`exp(-d / decay_divisor)` for one `d` cells away (or 1 anywhere in the
window without decay), 0 if there is none. The directional similarity is
the mean of these memberships over the changed cells of the first only;
cells that changed in neither do not enter it. The overall similarity is
the minimum of the two directions, so a simulation cannot score well by
placing much more (or much less) change than was observed.

## References

Hagen, A. (2003). Fuzzy set approach to assessing similarity of
categorical maps. International Journal of Geographical Information
Science, 17(3), 235-249. https://doi.org/10.1080/13658810210157822

Soares-Filho, B. S., Rodrigues, H. O., & Costa, W. L. (2009). Modeling
Environmental Dynamics with Dinamica EGO. Centro de Sensoriamento
Remoto, UFMG.
