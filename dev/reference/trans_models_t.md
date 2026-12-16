# Transition Models Table

`trans_models_t` holds the models that estimate, for each transition,
how likely a cell is to change: per transition and learner, the
learner's settings, its scores on held-out rows, and the model trained
on every row (`learner_full`) that
[`predict_trans_pot()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_pot_t.md)
uses.

Two functions fit the models, for the caller to assign to
`db$trans_models_t`:

- `fit_partial_models()` trains a candidate learner for each transition
  on part of its rows and scores it on the rows held out (the
  *holdout*). Call it once per candidate.

- `fit_full_models()` trains the models used for prediction, on every
  row. With `select_score`, it refits the best-scoring candidate of each
  transition and keeps its scores. With `learner`, it fits that learner
  directly, scoring it first on a `holdout` if one is given; without,
  `crossval_score` holds `no.crossval = 1`, so that
  [`predict_trans_pot()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_pot_t.md)
  can still select the model by that score.

`as_trans_models_t()` coerces a table to `trans_models_t`.

## Usage

``` r
as_trans_models_t(x)

fit_partial_models(
  db,
  learner,
  measures,
  holdout = "random",
  sample_frac = 0.7,
  block_size = NULL,
  max_train_rows = NULL,
  seed = NULL,
  compute = "default",
  id_trans = NULL,
  id_period_anterior = NULL,
  id_run = 0L
)

fit_full_models(
  db,
  learner = NULL,
  select_score = NULL,
  select_maximize = TRUE,
  measures = NULL,
  holdout = "none",
  sample_frac = 0.7,
  block_size = NULL,
  max_train_rows = NULL,
  seed = NULL,
  compute = "default",
  id_trans = NULL,
  id_period_anterior = NULL,
  id_run = 0L
)

# S3 method for class 'trans_models_t'
print(x, ...)

crossval_plots(db, id_run = NULL, id_trans = NULL, ...)
```

## Arguments

- x:

  A list or data.frame coercible to a data.table

- db:

  An
  [evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  instance

- learner:

  An mlr3 `Learner` or `AutoTuner` object that supports twoclass
  classification. Its `predict_type` is coerced to `"prob"` if not
  already set. A deep clone is trained for each transition. For an
  `AutoTuner`, the optimal inner learner is stored in `learner_spec`. In
  `fit_full_models()`, omit it to refit the stored candidates selected
  by `select_score`.

- measures:

  Either a character vector of mlr3 measure IDs (e.g.
  `c("classif.auc", "classif.acc")`) or a list of mlr3 `Measure` objects
  (e.g. `list(mlr3::msr("classif.auc"))`), to score the held-out rows.
  The scores are stored in `crossval_score`.

- holdout:

  How the rows held out for scoring are chosen. Land use change is
  clustered in space and time, so rows held out at random have neighbors
  in space or time among the training rows, and their scores tend to be
  optimistic about predicting other places or periods.

  - `"random"`: a random share of the rows, stratified by
    `did_transition`. The default of `fit_partial_models()`.

  - `"spatial"`: random square blocks of side `block_size`; the rows of
    a block are either all trained on or all held out. Not stratified,
    so the held-out rows may lack transitions when they are rare and the
    blocks few.

  - Integer anterior period IDs: the transitions from these periods are
    held out, the others trained on; e.g. the latest period, to score
    how well a model predicts a later period.

  - `"none"`: no holdout and no scores. The default of
    `fit_full_models()`.

- sample_frac:

  Numeric between 0 and 1, the share of the rows, or of the blocks, that
  a random or spatial holdout trains on. Default 0.7.

- block_size:

  Numeric, the side of the blocks of a spatial holdout, in the unit of
  the CRS of
  [coords_t](https://ethzplus.github.io/evoland.plus/dev/reference/coords_t.md).

- max_train_rows:

  Optional integer, the largest number of rows a learner is trained on,
  to keep fitting fast on large domains. `NULL` (default) trains on
  every row. A transition with more rows is trained on a random sample:
  it keeps the rows of the rarer outcome (usually the cells that
  changed), up to half of `max_train_rows`, and thins out the common
  one. The sampled rows are weighted so that the predicted probabilities
  stay comparable to those of a fit on every row, which needs a learner
  that supports weights. Rows held out for scoring are never sampled.

- seed:

  Optional integer seed, set before each transition's fit, so that the
  holdout, the sample of `max_train_rows` and a learner drawing random
  numbers replay.

- compute:

  Name of the mirai compute profile to run on, see
  [`map_evoland()`](https://ethzplus.github.io/evoland.plus/dev/reference/map_evoland.md):
  on its daemons when they are set, serially otherwise.

- id_trans:

  Optional integer vector of transition IDs; only these transitions are
  fitted. `NULL` (default) fits every viable transition. For
  `crossval_plots()`, a single transition ID whose models are plotted;
  `NULL` (default) plots every transition.

- id_period_anterior:

  Optional integer vector of anterior period IDs; only the transitions
  from these periods are trained on or held out, e.g. to leave out the
  latest period for a backcast. `NULL` (default) uses every observed
  period.

- id_run:

  Integer; the run to fit for. Its predictor selection is read through
  its lineage, and the models are labelled with it. For
  `crossval_plots()`, the run whose own models are plotted, without its
  lineage; `NULL` (default) plots every run.

- select_score:

  Character string; mlr3 measure ID (e.g. `"classif.auc"`) by which the
  best candidate of each transition is selected for refitting. Only
  without `learner`.

- select_maximize:

  Logical; if `TRUE` (default) the candidate with the highest
  `select_score` is selected; if `FALSE`, the lowest.

- ...:

  Passed to
  [`mlr3viz::autoplot.PredictionClassif()`](https://mlr3viz.mlr-org.com/reference/autoplot.PredictionClassif.html)

## Value

A data.table of class "trans_models_t" with columns:

- `id_run`: Foreign key to
  [runs_t](https://ethzplus.github.io/evoland.plus/dev/reference/runs_t.md)

- `id_trans`: Foreign key to
  [trans_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_meta_t.md)

- `learner_id`: mlr3 twoclass
  [LearnerClassif](https://mlr3.mlr-org.com/reference/LearnerClassif.html)
  key, e.g. `"classif.ranger"`

- `learner_params`: MAP of atomic scalar learner hyperparameters for
  querying; complete hyperparameters are captured by `learner_spec`. A
  model trained on a sample of its rows also holds `max_train_rows` and,
  if seeded, `train_seed`, see `fit_full_models()`. A fit that failed is
  recorded as a sentinel row whose `learner_params` holds a single
  `error_message` entry, and whose `learner_full` is `NULL`

- `learner_spec`: BLOB of serialized untrained mlr3 `Learner`; for
  AutoTuners, this is the optimal inner learner after tuning

- `crossval_score`: MAP of cross-validation performance scores (from
  `prediction$score(measures)`)

- `crossval_predictions`: BLOB of serialized mlr3 `PredictionClassif` on
  the held-out test split

- `learner_full`: BLOB of serialized trained mlr3 `Learner` fitted on
  the full dataset, used for extrapolation

## Methods (by generic)

- `print(trans_models_t)`: Print a trans_models_t object as yaml-style
  list; additional arguments silently ignored

## Functions

- `crossval_plots()`: Deserialize the cross-validation predictions and
  return their plots, made with
  [`mlr3viz::autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html),
  one per model. Requires the `mlr3viz` package.
