# Brier score of ensembles of simulated land use

Scores ensembles of simulated land use as probabilistic forecasts of the
observed land use. The figure of merit
([`figure_of_merit_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/figure_of_merit_v.md))
scores one run at a time and rewards allocators that concentrate change
on the most probable cells; an ensemble of realisations of a stochastic
allocator is better judged by how well the share of its realisations
that put a cell in a class forecasts where change happens.

For each ensemble of `m` runs and each scored cell, the forecast
probability of class `k` is the share of the runs that put the cell in
`k`. The multi-category **Brier score** (Brier 1950) is the squared
distance between that forecast and the observed class as a one-hot
vector, summed over the classes and averaged over the cells. It ranges
from 0 to 2; a single run scores 0 on a correct cell and 2 on any miss,
false alarm or wrong hit.

With few members, the forecast probabilities are coarse, which costs an
ensemble for its size rather than its skill. The **fair Brier score**
(Ferro 2014) subtracts that expected penalty,
`sum_k p_k (1 - p_k) / (m - 1)` per cell, and estimates the score of the
ensemble with infinitely many members. It equals the Brier score for
`m = 1`, and assumes exchangeable members: realisations of one allocator
from one set of potentials, not a mix of learners or parameters.

The **skill scores** compare against a reference forecast,
`1 - brier / brier_reference`: 0 for no better than the reference, 1 for
perfect, negative for worse. The reference is the uniform forecast
(Murphy 1988): each cell of an anterior class forecasts the observed
shares of that class's transitions, the cell-wise expectation of placing
the observed quantity of each transition at random within its class, as
`figure_of_merit_null` does.

Every run of an ensemble must hold LULC data of its own for
`id_period_post`, covering every scored cell; a run that does not is an
error. The members are read from their own rows of
[lulc_data_t](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_data_t.md)
and not through their lineage, through which a run that was never
allocated would read the observed land use and score as perfect. The
reference run's land use is read through its lineage.

## Usage

``` r
brier_score_v(
  db,
  id_period_anterior,
  id_period_post,
  id_run_reference,
  ensembles,
  by_anterior = FALSE,
  changeable_only = TRUE,
  exclude_id_lulc = integer(0)
)
```

## Arguments

- db:

  An
  [evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  instance

- id_period_anterior:

  Integer, period of the initial LULC data

- id_period_post:

  Integer, period of the observed and simulated LULC data

- id_run_reference:

  Integer, run holding the initial and observed LULC data

- ensembles:

  Named list of integer vectors, the runs of each ensemble, each listed
  once; or an integer vector for a single ensemble. Unnamed ensembles
  are numbered.

- by_anterior:

  Logical; if `TRUE`, report per anterior class instead of overall.

- changeable_only:

  Logical; if `TRUE` (default), score only the cells whose anterior
  class has a transition that is viable in the reference run, see
  [trans_viability_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_viability_t.md).
  The cells of other classes cannot change, and every forecast, the
  reference included, gets them right. The reference run's viability
  applies to every ensemble, so that all of them are scored on the same
  cells, even where members allow or disallow other transitions.

- exclude_id_lulc:

  Integer vector of classes; cells whose class in the reference run, at
  `id_period_anterior` or `id_period_post`, is one of them are ignored.
  Default none.

## Value

A
[`data.table::data.table()`](https://rdrr.io/pkg/data.table/man/data.table.html)
with one row per ensemble (and anterior class): `ensemble`, `n_members`,
(`id_lulc_anterior`), `n_cells`, `brier`, `brier_fair`,
`brier_reference`, `skill` and `skill_fair`. The skill scores are `NA`
where `brier_reference` is 0: in an anterior class that did not change
at all, the reference forecast is perfect and no forecast can improve on
it.

## References

Brier, G. W. (1950). Verification of forecasts expressed in terms of
probability. Monthly Weather Review, 78(1), 1-3.
https://doi.org/10.1175/1520-0493(1950)078\<0001:VOFEIT\>2.0.CO;2

Ferro, C. A. T. (2014). Fair scores for ensemble forecasts. Quarterly
Journal of the Royal Meteorological Society, 140(683), 1917-1923.
https://doi.org/10.1002/qj.2270

Murphy, A. H. (1988). Skill scores based on the mean square error and
their relationships to the correlation coefficient. Monthly Weather
Review, 116(12), 2417-2424.
https://doi.org/10.1175/1520-0493(1988)116\<2417:SSBOTM\>2.0.CO;2
