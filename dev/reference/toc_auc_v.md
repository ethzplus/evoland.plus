# AUC of the Total Operating Characteristic of ensembles of simulated land use

Scores how well an ensemble of simulated land use ranks the cells by
where change was observed. A cell's forecast of change is the share of
the ensemble's runs that changed it, as reported by
[`change_frequency_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/change_frequency_v.md).

The AUC is the probability that a cell that changed has a higher
forecast than one that did not. It is 1 if every changed cell ranks
above every unchanged one, and 0.5 for a random ranking. It is the area
under the Total Operating Characteristic (Pontius and Si 2014),
normalized to the range 0 to 1, and equals the area under the ROC curve
(Hanley and McNeil 1982).

The AUC only looks at the order of the forecasts, and hence at where an
ensemble places change, not at how much it places. An ensemble that
simulates too much or too little change is not penalized for it;
[`brier_score_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/brier_score_v.md)
scores both location and quantity.

The cells scored and the requirements on the ensemble's runs are those
of
[`brier_score_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/brier_score_v.md).

## Usage

``` r
toc_auc_v(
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
  are named by their position.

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
with one row per ensemble, or per ensemble and anterior class if
`by_anterior` is `TRUE`:

- `ensemble`, `n_members`

- `id_lulc_anterior`: only if `by_anterior` is `TRUE`.

- `n_cells`: number of cells scored.

- `n_changed`: number of scored cells that changed in the reference run.

- `auc`: `NA` if none or all of the scored cells changed.

## References

Hanley, J. A., & McNeil, B. J. (1982). The meaning and use of the area
under a receiver operating characteristic (ROC) curve. Radiology,
143(1), 29-36. https://doi.org/10.1148/radiology.143.1.7063747

Pontius, R. G., & Si, K. (2014). The total operating characteristic to
measure diagnostic ability for multiple thresholds. International
Journal of Geographical Information Science, 28(3), 570-583.
https://doi.org/10.1080/13658816.2013.862623
