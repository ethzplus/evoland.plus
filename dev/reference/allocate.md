# Allocate land use change

*Allocation* places the projected quantity of change in space: for each
period, it turns the land use at the start of the period (the *anterior*
land use) into the land use at its end (the *posterior* land use), given
the transition potentials and the demanded transition rates.

`allocate()` runs a contiguous sequence of periods for one or more runs.
For each period it

1.  predicts the transition potentials if `trans_pot_t` does not hold
    them yet, see
    [`predict_trans_pot()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_pot_t.md);

2.  builds the allocation context: the anterior land use, the
    allocation-ready potentials
    ([`trans_pot_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_pot_v.md)),
    the viable transitions, the quantity of change per transition and
    the allocation parameters;

3.  hands the context to the allocator, once per run, which returns the
    posterior land use;

4.  commits the land use of all runs to `lulc_data_t`, in which the
    neighbor predictors of the next period are counted, see
    [neighbor_predictors](https://ethzplus.github.io/evoland.plus/dev/reference/neighbor_predictors.md).

`allocate_one_period()` runs steps 1-3 for one period and returns the
land use without committing it. Use it to write your own loop: edit
`trans_pot_t` between prediction and allocation (e.g. theory-driven
shifts in potential due to policy interventions), edit the allocated
land use afterwards, or draw an ensemble of single-period realizations.
Commit it with `db$commit(x, "lulc_data_t", method = "upsert")`.

The allocator is one of
[`alloc_clumpy_spec()`](https://ethzplus.github.io/evoland.plus/dev/reference/alloc_clumpy_spec.md)
(stochastic, unbiased; the default),
[`alloc_greedy_spec()`](https://ethzplus.github.io/evoland.plus/dev/reference/alloc_greedy_spec.md)
(deterministic rank-and-fill) or
[`alloc_dinamica_spec()`](https://ethzplus.github.io/evoland.plus/dev/reference/alloc_dinamica_spec.md)
(Dinamica EGO's expander and patcher). It is not recorded: to document
it, add a column to
[runs_t](https://ethzplus.github.io/evoland.plus/dev/reference/runs_t.md).

## Usage

``` r
allocate(
  db,
  id_periods,
  allocator = alloc_clumpy_spec(),
  select_score,
  select_maximize,
  id_run,
  force_predict = FALSE,
  checkpoint = FALSE,
  compute = "default"
)

allocate_one_period(
  db,
  id_period_post,
  allocator = alloc_clumpy_spec(),
  select_score,
  select_maximize,
  id_run,
  potentials_ancestor = 0L,
  force_predict = FALSE
)
```

## Arguments

- db:

  An
  [evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  instance.

- id_periods:

  Integer vector of contiguous posterior period IDs to simulate.

- allocator:

  An allocator specification, see Description.

- select_score:

  Character; mlr3 measure ID (e.g. `"classif.auc"`) used to select the
  model for prediction, see
  [`predict_trans_pot()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_pot_t.md).

- select_maximize:

  Logical; maximize (`TRUE`) or minimize (`FALSE`) `select_score`.

- id_run:

  Integer vector of distinct runs to allocate, none of them a root run.
  Each reads its anterior land use, demand and allocation parameters
  through its lineage, and its allocated land use is written under it.
  For `allocate_one_period()`, several runs must share their ancestor
  `potentials_ancestor` generations up, and are all allocated on the
  context read under that ancestor. It is an error if one of them, or a
  run between it and that ancestor, holds anterior land use, transition
  viability, rates of the period or allocation parameters of its own.
  Allocate such runs one at a time, or with `allocate()`.

- force_predict:

  Logical; if `TRUE`, predict the transition potentials even if
  `trans_pot_t` already holds them for that run and the period. With
  `FALSE`, allocating a run's periods again reuses the potentials
  predicted from the land use of the earlier allocation.

- checkpoint:

  Logical; if `TRUE`, run the database's `$checkpoint()` once, after the
  last period (default `FALSE`). Every allocated period adds a snapshot
  to the catalog, and DuckLake neither expires snapshots nor merges
  small files on its own, so a study that runs many realizations grows
  until it is checkpointed. Set it on the last call of a batch, or call
  `db$checkpoint()` once the batch is done. Leave it off when other
  processes allocate into the same database at the same time: a
  checkpoint rewrites files they may be reading. How many snapshots it
  expires depends on the retention set on the database, see
  [ducklake_db](https://ethzplus.github.io/evoland.plus/dev/reference/ducklake_db.md).

- compute:

  Name of the mirai compute profile to allocate the runs of a period on,
  see
  [`map_evoland()`](https://ethzplus.github.io/evoland.plus/dev/reference/map_evoland.md).

- id_period_post:

  Integer posterior period ID.

- potentials_ancestor:

  Integer; how many generations up the lineage of `id_run` to take the
  transition potentials from: `0` (default) the run itself, `1` its
  parent, `2` its grandparent. They are predicted under that run if
  missing. Use `1` to let sibling runs (e.g. a Monte Carlo ensemble of
  allocations) share their parent's potentials. `2` only makes sense if
  the parent's siblings share the same transition potentials too.
  `allocate()` takes the parent's potentials where a run branches off,
  see Description.

## Value

`allocate()`: called for its side effects on `lulc_data_t` and
`trans_pot_t`; returns `NULL` invisibly. `allocate_one_period()`: an
[lulc_data_t](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_data_t.md)
with the posterior land use of each run.

## Runs, branches and seeds

`allocate()` takes a vector of runs, e.g. an ensemble of stochastic
realizations, or runs that branch off one another. Each must have a
parent: a root run, such as the base run 0, is intended to hold observed
LULC data, so allocating into it is an error. `allocate()` reads two
columns of
[runs_t](https://ethzplus.github.io/evoland.plus/dev/reference/runs_t.md):

- `id_period_eval_start`: the period a run *branches off* its parent.
  The run allocates the periods of `id_periods` from this one on, and
  reads the earlier ones from its lineage. Without it, the run allocates
  every period of `id_periods`.

- `rng_seed`: before allocating a period, R's default random number
  generator is seeded with `rng_seed + id_period`, so that a run's land
  use replays whichever runs it is allocated with, and on whichever
  process. Runs without a seed draw from the caller's generator. Seeding
  does not change the state of the caller's generator.

Periods are allocated one after the other. Within a period, all runs
that have reached it are allocated, spread over the mirai daemons of
`compute` (see
[`map_evoland()`](https://ethzplus.github.io/evoland.plus/dev/reference/map_evoland.md)),
and their land use is committed once all are done. This way a branch
finds the land use of the run it branches off. Transition potentials are
predicted beforehand, on the calling process.

In the period it branches off, a run reuses what its parent already has:

- It allocates on its parent's transition potentials, unless it holds
  one of their inputs itself: anterior land use, predictors before that
  period, models
  ([trans_models_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_models_t.md)),
  potentials, or transition viability
  ([trans_viability_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_viability_t.md)).

- If it also holds no rates or allocation parameters, it shares its
  parent's allocation context, which is built once for all such
  branches.

The demanded quantity of change is, for each transition viable in the
run (see
[trans_viability_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_viability_t.md)),
`rate * n_anterior` cells, where `rate` is the transition's rate in
`trans_demand_t` for the posterior period and `n_anterior` the number of
cells of its anterior class in the anterior land use. Transitions
without a rate change no cells. The quantities are rounded to whole
cells per anterior class, so that its transitions never demand more
cells than it has: together they demand `round(sum(rate) * n_anterior)`
cells. Each gets its quantity rounded down, and the cells left over go
to the transitions with the largest fractions, among equal fractions to
the lowest `id_trans`.

Allocation stops with an error if the potentials of a transition cannot
meet its demand. This happens if no cell has a positive potential, or if
the potentials are concentrated on fewer cells than the transition
demands; see
[`trans_pot_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_pot_v.md).

How closely the allocated land use meets the demand depends on the
allocator: the greedy allocator meets it exactly where enough candidate
cells exist, CLUMPY's uSAM on average and its uPAM to within a patch,
see
[`alloc_clumpy_spec()`](https://ethzplus.github.io/evoland.plus/dev/reference/alloc_clumpy_spec.md).
Dinamica EGO meets it unless other transitions take the cells it draws
from, see
[`alloc_dinamica_spec()`](https://ethzplus.github.io/evoland.plus/dev/reference/alloc_dinamica_spec.md).

The rates are not adjusted when an allocator misses the demand: the next
period applies its rates to the land use the run actually has. A gap
that persists points at the transition potentials. To diagnose it,
compare the demanded and realized cells per transition in
[`trans_rates_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_rates_v.md),
and the class areas of the run in
[`lulc_area_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_area_v.md)
with those of
[`trans_rate_areas()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_demand_t.md),
which the run would have if it had met its rates exactly in every period
since the last observed one.
