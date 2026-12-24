# Demanded and Realized Transition Rates

Compares the transition rates a run was asked to allocate with the rates
found in its actually allocated land use. Useful to diagnose where
allocators cannot meet a given demand. The realized rates are counted
like the observed rates in
[`derive_trans_demand_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_demand_t.md),
but for every period, including the ones the run allocated.

## Usage

``` r
trans_rates_v(db, id_run = NULL)
```

## Arguments

- db:

  An
  [evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  instance

- id_run:

  Optional integer vector of run IDs; `NULL` (default) reads every run.
  The rates and land use of each run are read through its lineage.

## Value

A
[`data.table::data.table()`](https://rdrr.io/pkg/data.table/man/data.table.html)
with one row per run, period and transition that was demanded, also at a
rate of 0, or happened. In observed periods the run did not allocate,
both rates are the observed ones.

- `id_run`, `id_period`, `id_trans`

- `count_demanded`: the cells
  [`allocate()`](https://ethzplus.github.io/evoland.plus/dev/reference/allocate.md)
  demands for that rate, from the land use the run itself has at the
  start of the period; `NA` if there is none. A transition the run
  disallows (see
  [trans_viability_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_viability_t.md))
  keeps its demand here, although
  [`allocate()`](https://ethzplus.github.io/evoland.plus/dev/reference/allocate.md)
  skips it. Rates of a class that sum above 1 demand more cells here
  than the class has, and
  [`allocate()`](https://ethzplus.github.io/evoland.plus/dev/reference/allocate.md)
  refuses them.

- `rate_demanded`: `rate` from
  [trans_demand_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_demand_t.md).
  Both are `NA` if the run has no demand for the transition in that
  period.

- `count_realized`, `rate_realized`: counted from the land use. 0 if the
  transition did not happen, `NA` if it cannot be counted because the
  anterior class has no cells or the period has no land use.
