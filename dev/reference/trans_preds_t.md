# Create Transition-Predictor Relationship Table

Creates a trans_preds_t table, which lists the transition / predictor
pairs a run considers. `is_selected` says which of them the transition
models use: feature selection sets it to `FALSE` for the predictors it
prunes. Further columns, such as the filter scores of
`derive_trans_preds_t()`, are added to the table as they are written;
they are for reporting only. When writing a selection back, assign the
scored table with its flags rather than a subset of it: rows left out of
the assignment keep the flags they had.

## Usage

``` r
as_trans_preds_t(x)

# S3 method for class 'trans_preds_t'
print(x, nrow = 10, ...)

derive_trans_preds_t(
  db,
  id_run = 0L,
  filter = NULL,
  id_trans = NULL,
  compute = "default",
  ...
)
```

## Arguments

- x:

  A list or data.frame coercible to a trans_preds_t object. If missing,
  an empty table will be created. If it has no `is_selected` column,
  every pair is selected.

- nrow:

  see
  [data.table::print.data.table](https://rdrr.io/pkg/data.table/man/print.data.table.html)

- ...:

  For `derive_trans_preds_t()`, passed to
  [`mlr3filters::flt()`](https://mlr3filters.mlr-org.com/reference/flt.html)
  if `filter` is a string; for
  [`print()`](https://rdrr.io/r/base/print.html), passed to
  [data.table::print.data.table](https://rdrr.io/pkg/data.table/man/print.data.table.html)

- db:

  An
  [evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  instance with populated trans_meta_t and pred_meta_t tables

- id_run:

  Integer, the run to derive the pairs for.

- filter:

  `NULL`, an
  [mlr3filters::Filter](https://mlr3filters.mlr-org.com/reference/Filter.html)
  object, or a character string naming a filter for
  [`mlr3filters::flt()`](https://mlr3filters.mlr-org.com/reference/flt.html).
  The filter must be compatible with the feature data types; compare
  your `pred_meta_t` table to <https://mlr3filters.mlr-org.com>.

- id_trans:

  Optional integer vector of transition IDs; only their pairs are
  returned. `NULL` (default) returns the pairs of every viable
  transition.

- compute:

  Name of the mirai compute profile to score on, see
  [`map_evoland()`](https://ethzplus.github.io/evoland.plus/dev/reference/map_evoland.md):
  on its daemons when they are set, serially otherwise.

## Value

A data.table of class "trans_preds_t" with columns:

- `id_run`: Foreign key to
  [runs_t](https://ethzplus.github.io/evoland.plus/dev/reference/runs_t.md)

- `id_pred`: Foreign key to
  [pred_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/pred_meta_t.md)

- `id_trans`: Foreign key to
  [trans_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_meta_t.md)

- `is_selected`: Whether the models of the transition use the predictor

## Details

A run that changes its selection must also refit its models: the models
it inherits need the predictors they were fitted with, and
[`predict_trans_pot()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_pot_t.md)
stops if one is missing.

## Methods (by generic)

- `print(trans_preds_t)`: Print a trans_preds_t object, passing params
  to data.table print

## Functions

- `derive_trans_preds_t()`: The transition / predictor pairs of a run,
  for the caller to assign. Without `filter`, every predictor for every
  transition viable in the run, all selected; assigning it starts or
  resets a run's selection. With `filter`, the pairs the run selects,
  scored by an mlr3filters filter: the table gains a column named after
  the filter's id. Set `is_selected` from the score and assign the
  table, e.g.
  `scores[, is_selected := importance > 100]; db$trans_preds_t <- scores`,
  which also stores the scores. Since only the selected pairs are
  scored, a second filter refines the selection of the first. A run
  without any pairs is scored on every pair.

## Examples

``` r
if (FALSE) { # \dontrun{
# a typical selection step
db$trans_preds_t <- derive_trans_preds_t(db)
scores <- derive_trans_preds_t(db, filter = "importance")
scores[, is_selected := importance > 100]
db$trans_preds_t <- scores
} # }
```
