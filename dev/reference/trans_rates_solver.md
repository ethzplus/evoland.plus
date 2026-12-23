# Demand-driven transition rate solver

A coupled linear program that derives per-transition flows from
per-class area targets: `derive_trans_demand_t(method = "targets")`, see
[trans_demand_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_demand_t.md)
for when to choose it. The functions here are its diagnostics, which
take their inputs from a run in the same way.

## Usage

``` r
trans_rate_bounds(db, id_run = 0L, include_persistence = TRUE)

trans_rate_reachability(db, id_run = 0L)
```

## Arguments

- db:

  An
  [evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  instance

- id_run:

  Integer; the run whose land use, rates and viability are read, through
  its lineage

- include_persistence:

  Whether to reconstruct the `i -> i` diagonal as `1 - sum(rate)` over
  all transitions out of `i`. The diagonal is not part of
  [trans_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_meta_t.md)
  but the LP needs it; without it, persistence is left unbounded.

## Value

`trans_rate_bounds()` returns a data.table with `id_trans` (`NA` on the
diagonal), `id_lulc_anterior`, `id_lulc_posterior`, `min_rate`,
`max_rate`, `ref_rate` (the historic mean, for the optional
historic-preference term) and `is_viable`.

`trans_rate_reachability()` returns a data.table with `id_lulc`,
`id_period`, `area_init`, `area_min` and `area_max`, in cells.

## Details

The model works in three unit layers: scenario targets may be given as a
share of the landscape (grid-independent), the LP itself is solved in
shares and reported in cells (readable diagnostics), and the result is
returned as a
[trans_demand_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_demand_t.md)
for the caller to commit, with both a `rate` (what
[`trans_pot_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_pot_v.md)
and the allocators read) and a `count` of cells.

The program is built and solved by the
[trans_rate_lp](https://ethzplus.github.io/evoland.plus/dev/reference/trans_rate_lp.md)
class; build one directly to inspect the program, or to solve from
inputs that are not in a database. Decision variables are the per-period
flows between classes and the per-period class areas. Constraints are
the initial condition, row and column closure, total-area conservation,
softly penalized per-transition rate bounds derived from observed
history, an optional hard monotonic direction per class, and optional
soft trajectory-shape and smoothness terms. The objective is a weighted
sum of slack penalties, normalized per class so that small classes are
not ignored.

## Functions

- `trans_rate_bounds()`: Derive per-transition minimum and maximum rate
  bounds from the observed rates of a run, for the transitions of
  [`trans_meta_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_meta_t.md)
  with the run's viability. Rates are annualized before the minimum and
  maximum are taken and then re-inflated to the length of an
  extrapolated period, because observed periods are typically irregular.
  Transitions without a rate in a given period count as a rate of 0 for
  that period, not as missing – otherwise `min_rate` is biased upward.

- `trans_rate_reachability()`: Reachability precheck: the areas each
  class can attain at each extrapolated period under mass balance and
  *hard* historic maximum rates, ignoring targets. Persistence is left
  free and minimum rates are not imposed, which makes this the loosest
  honest question – "can this class get there at all, given that no
  transition has ever moved faster than it historically did?".

## Reachability

Elicited scenario targets are normative and routinely lie outside the
envelope of observed transition rates. `trans_rate_reachability()`
quantifies this without needing a target, and `method = "targets"` runs
it as a precheck: it *reports* how far outside history each target is
and only fails on gross violations (see `max_reachability_ratio`). A
solver that does not report how far outside history it went is actively
misleading, so the diagnostics are attached to the rates it returns, not
printed as debug output.

## Solver dependency

The formulation is deliberately kept inside what
[`lpSolve::lp()`](https://rdrr.io/pkg/lpSolve/man/lp.html) can express.
Terms that would usually be written as quadratic penalties (terminal
fit, historic preference, fairness across classes) are implemented as
their L1 or minimax equivalents, which are linear.

`lpSolve` is a *suggested* dependency, because most of evoland.plus
never solves a linear program: `trans_rate_bounds()` and
[`trans_rate_areas()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_demand_t.md)
work without it, while `trans_rate_reachability()` and
`method = "targets"` need it installed and say so if it is missing.

## See also

[trans_rate_lp](https://ethzplus.github.io/evoland.plus/dev/reference/trans_rate_lp.md),
[trans_demand_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_demand_t.md),
[trans_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_meta_t.md),
[periods_t](https://ethzplus.github.io/evoland.plus/dev/reference/periods_t.md)
