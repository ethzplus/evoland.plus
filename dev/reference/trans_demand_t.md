# Create Transition Demand Table

Creates a trans_demand_t table that stores the change a run demands, per
period and transition. A row holds a rate: the share of the cells of the
anterior class that
[`allocate()`](https://ethzplus.github.io/evoland.plus/dev/reference/allocate.md)
is asked to change in that period. The rows of observed periods hold the
observed rates, which a hindcast is asked to reproduce.
`derive_trans_demand_t()` finds the rates of both for a run.

## Usage

``` r
as_trans_demand_t(x)

derive_trans_demand_t(
  db,
  id_run = 0L,
  method = c("observed", "trend", "targets"),
  ...
)

# S3 method for class 'trans_demand_t'
print(x, nrow = 10, ...)

trans_rate_areas(db, id_run = 0L)
```

## Arguments

- x:

  A list or data.frame coercible to a data.table

- db:

  An
  [evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  instance

- id_run:

  Integer; the run whose land use is read, through its lineage, and
  whose `id_run` the rates carry

- method:

  One of `"observed"`, `"trend"` or `"targets"`, see Deriving rates

- ...:

  For `derive_trans_demand_t(method = "targets")`, `targets`, `shapes`
  and solver options, see Deriving rates; for
  [`print()`](https://rdrr.io/r/base/print.html), passed to
  [data.table::print.data.table](https://rdrr.io/pkg/data.table/man/print.data.table.html)

- nrow:

  see
  [data.table::print.data.table](https://rdrr.io/pkg/data.table/man/print.data.table.html)

## Value

A data.table of class "trans_demand_t" with columns:

- `id_run`: Foreign key to
  [runs_t](https://ethzplus.github.io/evoland.plus/dev/reference/runs_t.md)

- `id_period`: Foreign key to
  [periods_t](https://ethzplus.github.io/evoland.plus/dev/reference/periods_t.md)

- `id_trans`: Foreign key to
  [trans_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_meta_t.md)

- `rate`: Transition rate: count of transitions in (id_trans, id_period)
  over number of cells of id_lulc_anterior at the start of id_period

`trans_rate_areas()` returns a data.table with `id_lulc`, `id_period`
and `area`; `id_period` is the period whose *state* the area describes,
so the initial state carries the last observed period.

## Details

A run inherits rates per period and transition, see
[runs_t](https://ethzplus.github.io/evoland.plus/dev/reference/runs_t.md).
A rate of 0 demands that the transition does not happen. Without a row,
a transition takes the rate of the closest ancestor that has one, and
does not happen if there is none.

`rate` sets the quantity of change:
[`allocate()`](https://ethzplus.github.io/evoland.plus/dev/reference/allocate.md)
demands `rate * n_anterior` cells of each transition, in whole cells,
with `n_anterior` taken from the anterior land use it allocates from.
The rates a run reads for the transitions out of one class may not sum
above 1, as the class would lose more cells than it has:
[`allocate()`](https://ethzplus.github.io/evoland.plus/dev/reference/allocate.md)
and `trans_rate_areas()` stop with an error. This can happen if a run
holds some rates of a class itself and inherits the others.
[`trans_rates_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_rates_v.md)
returns the demanded cells of a run, next to the ones it changed. How
closely the allocators meet the demand differs, see
[`allocate()`](https://ethzplus.github.io/evoland.plus/dev/reference/allocate.md).

## Methods (by generic)

- `print(trans_demand_t)`: Print a trans_demand_t object, passing params
  to data.table print

## Functions

- `trans_rate_areas()`: Replay the committed rates of a run's
  extrapolated periods forward from its last observed land use, to
  recover the class areas they imply. Transitions without a row, or not
  viable for the run, are implied to be zero, so the residual
  `1 - sum(rate)` of each class persists. This is what makes a solved
  trajectory recoverable from a trans_demand_t alone, and therefore
  comparable against the areas an allocation run actually realized.

## Deriving rates

`derive_trans_demand_t()` returns the rates of a run, ready to commit.
The observed rates are, per period and transition, the share of the
cells of `id_lulc_anterior` that turned into `id_lulc_posterior`, in the
observed periods of the run's land use, which is simulated where the run
has allocated them, see
[runs_t](https://ethzplus.github.io/evoland.plus/dev/reference/runs_t.md).
A transition of
[trans_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_meta_t.md)
that did not happen in a period gets a rate of 0. It gets no row if its
anterior class had no cells, as the rate is undefined then. `method`
chooses whether and how the extrapolated periods get rates too:

- `"observed"`: the observed rates only.

- `"trend"`: the observed rates, and a trend for the extrapolated
  periods. Per transition, the logit of the rate is regressed on the mid
  date of the period, which keeps the extrapolated rates between 0
  and 1. The observed rates are rescaled to the mean length of the
  observed periods for this, and the extrapolated rates to the length of
  their own period. Periods in which a transition did not happen are
  left out of its regression, and a transition that never happened gets
  a rate of 0. One without an observed rate gets no row. If the
  extrapolated outflows of a class sum above 1, they are scaled down to
  sum to 1. The regressions take no scenario.

- `"targets"`: the observed rates, and the rates a linear program finds
  to take the landscape from its last observed state to class `targets`
  over the extrapolated periods, staying within the envelope of observed
  rates where the targets allow; see
  [trans_rates_solver](https://ethzplus.github.io/evoland.plus/dev/reference/trans_rates_solver.md).
  Transitions it does not need or the run disallows get a rate of 0. The
  solver's diagnostics, how far it departed from the targets and from
  observed history, are attached to the result as the attribute
  `"diagnostics"` (see `diagnostics` in
  [trans_rate_lp](https://ethzplus.github.io/evoland.plus/dev/reference/trans_rate_lp.md)).
  Committing the rates discards them.

Rates are per period, not per year, and the rates of observed periods
stay as observed. Where `"trend"` and `"targets"` relate periods of
unequal length (`period_length_d` of
[periods_t](https://ethzplus.github.io/evoland.plus/dev/reference/periods_t.md)),
they rescale the rates of each class: the share of the class that
persists compounds over time, and the transitions divide the rest in
proportion to their rates.

The `...` of `method = "targets"` carry the scenario, everything else
comes from `db`:

- `targets`: a data.table with `id_lulc` and either `area` (cells) or
  `share` (of the landscape), for every class of the last observed
  period.

- `shapes`: a data.table with `id_lulc` and `shape`, the elicited
  trajectory per class; `NULL` (the default) for none.

- the solver options of
  [trans_rate_lp](https://ethzplus.github.io/evoland.plus/dev/reference/trans_rate_lp.md),
  such as the penalty weights, `monotone`, `terminal_band` and
  `max_reachability_ratio`.

`"observed"` and `"trend"` take no `...`.
