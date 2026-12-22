# Transition Models and Their Cross-Validation Results

Read the models in
[trans_models_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_models_t.md)
in a form ready for analysis and plotting, e.g. with
[mlr3viz](https://mlr3viz.mlr-org.com/). Each reads the models as
stored, each model once, with `id_run` the run it was fitted for.

- `trans_models_v()` returns the rows of
  [trans_models_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_models_t.md)
  with the mlr3 objects deserialized: `learner_spec` and `learner_full`
  hold `Learner` objects, `crossval_predictions` `PredictionClassif`
  objects, and each is `NULL` where a row holds none. Deserializing
  every trained model in `learner_full` can take much memory; leave it
  out of `cols` where it is not needed. Without `cols`, `id_run_users`
  lists the runs that use each model: a run uses the models of a
  transition from the closest run in its lineage that has any, as
  [`predict_trans_pot()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_pot_t.md)
  does.

- `crossval_scores_v()` returns the cross-validation scores, one row per
  run, transition, learner and measure. A failed fit has one row, with
  `measure` and `score` `NA`. A model fitted without a holdout has a
  single row with `measure` `"no.crossval"` and `score` 1, see
  [`fit_full_models()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_models_t.md).

- `crossval_predictions_v()` returns the predictions on the held-out
  rows of every model that has them, bound into one table. `row_ids` are
  the row IDs of the mlr3 task the model was fitted on; they do not
  identify a coordinate point or period on their own.

## Usage

``` r
trans_models_v(db, id_run = NULL, id_trans = NULL, cols = NULL)

crossval_scores_v(db, id_run = NULL, id_trans = NULL)

crossval_predictions_v(db, id_run = NULL, id_trans = NULL)
```

## Arguments

- db:

  An
  [evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  instance

- id_run:

  Optional integer vector of run IDs; only the models fitted for these
  runs are read. `NULL` (default) reads the models of every run.

- id_trans:

  Optional integer vector of transition IDs; only their models are read.
  `NULL` (default) reads every transition.

- cols:

  Optional character vector of the columns of
  [trans_models_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_models_t.md)
  to return. `NULL` (default) returns all of them.

## Value

A
[`data.table::data.table()`](https://rdrr.io/pkg/data.table/man/data.table.html):

- `trans_models_v()`: the columns of
  [trans_models_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_models_t.md)
  and `id_run_users`, an integer vector of run IDs per model; or only
  the columns named in `cols`.

- `crossval_scores_v()`: `id_run`, `id_trans`, `id_lulc_anterior`,
  `id_lulc_posterior`, `learner_id`, `measure` and `score`.

- `crossval_predictions_v()`: `id_run`, `id_trans` and `learner_id`,
  followed by the columns of
  [`data.table::as.data.table()`](https://rdrr.io/pkg/data.table/man/as.data.table.html)
  on a `PredictionClassif`: `row_ids`, `truth`, `response`, `prob.TRUE`
  and `prob.FALSE`.

## Examples

``` r
if (FALSE) { # \dontrun{
predictions <- trans_models_v(db, id_trans = 1L)[["crossval_predictions"]]
predictions[[1L]]$score(mlr3::msr("classif.logloss"))
# with mlr3viz installed, a ROC curve: mlr3viz::autoplot(predictions[[1L]], type = "roc")
} # }
```
