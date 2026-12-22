# Create Transition Potential Table

Creates a `trans_pot_t` table, which stores the transition potential of
each transition at each coordinate point for a posterior period,
`id_period_post`. `predict_trans_pot()` estimates it from the LULC data
and predictors of the period before.

## Usage

``` r
as_trans_pot_t(x)

# S3 method for class 'trans_pot_t'
print(x, nrow = 10, ...)

predict_trans_pot(
  db,
  id_period_post,
  select_score,
  select_maximize,
  force = FALSE,
  id_run = 0L
)
```

## Arguments

- x:

  A list or data.frame coercible to a data.table

- nrow:

  see
  [data.table::print.data.table](https://rdrr.io/pkg/data.table/man/print.data.table.html)

- ...:

  passed to
  [data.table::print.data.table](https://rdrr.io/pkg/data.table/man/print.data.table.html)

- db:

  An
  [evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  instance

- id_period_post:

  scalar integerish, the period to predict for, see
  [`pred_wide_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/pred_wide_v.md)

- select_score:

  character scalar, name of score/measure to identify best fitting model

- select_maximize:

  logical scalar, whether to maximize or minimize `select_score`

- force:

  logical, predict even if `trans_pot_t` already holds potentials for
  `id_run` and the period (potentials inherited from an ancestor run do
  not count)

- id_run:

  integer, the run to predict for: its models, predictors and anterior
  land use are read through its lineage, and the potentials are written
  under it

## Value

A data.table of class "trans_pot_t" with columns:

- `id_run`: Foreign key to
  [runs_t](https://ethzplus.github.io/evoland.plus/dev/reference/runs_t.md)

- `id_trans`: Foreign key to
  [trans_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_meta_t.md)

- `id_period_post`: Foreign key to
  [periods_t](https://ethzplus.github.io/evoland.plus/dev/reference/periods_t.md),
  the posterior period

- `id_coord`: Foreign key to
  [coords_t](https://ethzplus.github.io/evoland.plus/dev/reference/coords_t.md)

- `value`: Raw transition potential in \[0, 1\], as predicted by the
  transition's model

`predict_trans_pot()`: called for side effect; commit `trans_pot_t` to
database

## Details

[`print()`](https://rdrr.io/r/base/print.html): Print a trans_pot_t
object, passing params to data.table print

`predict_trans_pot()`: For each viable transition in `id_run`, predict
the raw transition potential for a given period and store it in
`trans_pot_t` in the database. Raw potentials are per-transition MLR3
model probabilities; they are **not** yet allocation-ready (not
column-scaled to target rates, not row-closed to max probability of 1).
Use
[`trans_pot_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_pot_v.md)
to obtain allocation-ready values. The predictors of all viable
transitions are read at once, so the neighbor predictors are counted
once. Their potentials are committed together, so an interrupted
prediction writes none. With `force = TRUE`, they replace any potentials
the run already holds for the period. The learners have
`parallel_predict` enabled, see
[mlr3::Learner](https://mlr3.mlr-org.com/reference/Learner.html): the
prediction task is automatically chunked out to any
[future](https://future.futureverse.org/) workers available.
