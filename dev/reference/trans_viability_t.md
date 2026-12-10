# Create Transition Viability Table

Says whether a transition of
[trans_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_meta_t.md)
is viable for modelling in a run. A transition can be excluded for
conceptual reasons (`exclude_anterior`, `exclude_posterior`), because it
is observed too rarely (`min_cardinality_abs`, `min_frequency_rel`), or
to compare runs with and without it.

## Usage

``` r
as_trans_viability_t(x)

derive_trans_viability_t(
  db,
  min_cardinality_abs = NULL,
  min_frequency_rel = NULL,
  exclude_anterior = NULL,
  exclude_posterior = NULL,
  id_run = 0L
)

# S3 method for class 'trans_viability_t'
print(x, nrow = 10, ...)
```

## Arguments

- x:

  A list or data.frame coercible to a data.table

- db:

  An
  [evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  instance, whose `trans_meta_t` is read

- min_cardinality_abs:

  Minimum absolute number of transitions for viability (optional)

- min_frequency_rel:

  Minimum relative frequency of transitions for viability (optional)

- exclude_anterior:

  Vector of id_lulc values to exclude as anterior (source) classes

- exclude_posterior:

  Vector of id_lulc values to exclude as posterior (target) classes

- id_run:

  Integer, the run the rows are for; 0, the root run, for the defaults

- nrow:

  see
  [data.table::print.data.table](https://rdrr.io/pkg/data.table/man/print.data.table.html)

- ...:

  passed to
  [data.table::print.data.table](https://rdrr.io/pkg/data.table/man/print.data.table.html)

## Value

A data.table of class "trans_viability_t" with columns:

- `id_run`: Foreign key to
  [runs_t](https://ethzplus.github.io/evoland.plus/dev/reference/runs_t.md)

- `id_trans`: Foreign key to
  [trans_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_meta_t.md)

- `is_viable`: Whether the transition is viable for modelling in this
  run (and the runs inheriting from it)

## Details

The defaults are the rows of the root run, 0; a run stores a row per
transition it changes. Each transition takes the row of the closest run
in the lineage that has one and is viable without any.
`trans_meta_v(db, id_run)` returns the resolved set, which the run's
predictor selection, model fitting, prediction and allocation work on. A
run that branches off its parent (see
[`allocate()`](https://ethzplus.github.io/evoland.plus/dev/reference/allocate.md))
and holds rows of its own predicts its own transition potentials.

    db$trans_viability_t <- derive_trans_viability_t(db, min_cardinality_abs = 5L)
    # run 1 also disallows transition 3
    db$trans_viability_t <- as_trans_viability_t(list(id_run = 1L, id_trans = 3L, is_viable = FALSE))

## Methods (by generic)

- `print(trans_viability_t)`: Print a trans_viability_t object, passing
  params to data.table print

## Functions

- `derive_trans_viability_t()`: Mark each transition of
  `db$trans_meta_t` as viable unless it is excluded or falls below the
  thresholds; with both thresholds, a transition is non-viable only if
  it falls below both.
