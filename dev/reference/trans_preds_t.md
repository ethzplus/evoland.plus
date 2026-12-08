# Create Transition-Predictor Relationship Table

Creates a trans_preds_t table, which lists the transition / predictor
pairs a run considers. `is_selected` says which of them the transition
models use: feature selection sets it to `FALSE` for the predictors it
prunes. Further columns, such as the scores of
`get_pred_filter_score()`, are added to the table as they are written;
they are for reporting only. When writing a selection back, assign the
scored table with its flags rather than a subset of it: rows left out of
the assignment keep the flags they had.

## Usage

``` r
as_trans_preds_t(x)

# S3 method for class 'trans_preds_t'
print(x, nrow = 10, ...)

set_full_trans_preds(self, reset = FALSE, id_run = 0L)

get_pred_filter_score(
  self,
  filter = "correlation",
  id_trans = NULL,
  compute = "default",
  id_run = 0L,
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

  Additional arguments passed to `flt` if `filter` is a character string

- self:

  An
  [evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  instance with populated trans_meta_t and pred_meta_t tables

- reset:

  Bool, start the run's selection over? This removes the run's rows,
  including their score columns' values, before writing the full set.

- id_run:

  Integer, the run to write the predictor sets for, or to score.

- filter:

  An
  [mlr3filters::Filter](https://mlr3filters.mlr-org.com/reference/Filter.html)
  object or a character string specifying the filter method, retrieved
  via
  [mlr3filters::flt](https://mlr3filters.mlr-org.com/reference/flt.html).
  Note that your filter must be compatible with the feature data types;
  compare your `pred_meta_t` table to <https://mlr3filters.mlr-org.com>
  for filter compatibility.

- id_trans:

  Optional integer vector of transition IDs; only these transitions are
  scored. `NULL` (default) scores every transition with selected
  predictors.

- compute:

  Name of the mirai compute profile to run on, see
  [`map_evoland()`](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db_util.md):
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

## Methods (by generic)

- `print(trans_preds_t)`: Print a trans_preds_t object, passing params
  to data.table print

## Functions

- `set_full_trans_preds()`: Set an initial full set of transition /
  predictor relations for a run: every predictor for every transition
  viable in the run, all selected

- `get_pred_filter_score()`: Get a filter score for the selected
  transition-predictor relationships based on mlr3filters. Returns
  trans_preds_t with an additional column named after the filter\$id.
  The filter score can be used for feature selection: set `is_selected`
  according to the score and write the table back, e.g.
  `scores[, is_selected := importance > 100]; db$trans_preds_t <- scores`.
  Writing it back also stores the scores. Only the selected pairs are
  scored, so a second filter refines the selection of the first.

## Examples

``` r
if (FALSE) { # \dontrun{
# a typical selection step
scores <- db$get_pred_filter_score("importance")
scores[, is_selected := importance > 100]
db$trans_preds_t <- scores
} # }
```
