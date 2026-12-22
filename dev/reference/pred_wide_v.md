# Predictors in Wide Format

Fetch the predictors in a wide table for transition modeling, used to
create a design matrix for both transition model training and feature
selection
([trans_preds_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_preds_t.md)).
Also used in to fetch the data needed for prediction
([`trans_pot_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_pot_t.md)).
A predictor is read from the most specific run that holds it for the
anterior period, falling back to static data (`id_period = 0`). A run's
own static data therefore does not override an ancestor's data for the
anterior period. A point without a value gets the predictor's
`fill_value`, see
[pred_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/pred_meta_t.md).
Neighbor predictors are counted in the LULC data of the anterior period,
see
[neighbor_predictors](https://ethzplus.github.io/evoland.plus/dev/reference/neighbor_predictors.md).

## Usage

``` r
pred_wide_v(
  db,
  id_period_anterior,
  id_trans = NULL,
  id_pred = NULL,
  id_run = 0L
)
```

## Arguments

- db:

  An
  [evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  instance

- id_period_anterior:

  Integer vector of anterior period IDs, see
  [periods_t](https://ethzplus.github.io/evoland.plus/dev/reference/periods_t.md).

- id_trans:

  Integer vector of transition IDs, see
  [trans_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_meta_t.md).
  Only those viable for `id_run` are read, see
  [trans_viability_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_viability_t.md);
  `NULL` (default) reads all of them.

- id_pred:

  Optional integer vector of predictor IDs, see
  [pred_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/pred_meta_t.md).
  `NULL` (default) reads the predictors selected for any of the
  transitions in
  [trans_preds_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_preds_t.md).

- id_run:

  Integer; the run whose land use, predictors and predictor selection
  are read, through its lineage.

## Value

A
[`data.table::data.table()`](https://rdrr.io/pkg/data.table/man/data.table.html),
ordered by `id_coord` and `id_period_anterior`, so that subsampling and
order-sensitive learners replay:

- `id_coord`: Foreign key to
  [coords_t](https://ethzplus.github.io/evoland.plus/dev/reference/coords_t.md)

- `id_period_anterior`: Foreign key to
  [periods_t](https://ethzplus.github.io/evoland.plus/dev/reference/periods_t.md)

- `id_lulc_anterior`: The land use class of the point in the anterior
  period, foreign key to
  [lulc_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_meta_t.md)

- `id_lulc_posterior`: The land use class of the point in the following
  period; `NA` where the run has no land use for it

- `id_pred_<n>`: One column per predictor, in increasing order of
  `id_pred`, of the type given in
  [pred_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/pred_meta_t.md)
