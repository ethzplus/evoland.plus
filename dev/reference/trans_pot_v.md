# Allocation-Ready Transition Potentials

The raw potentials stored in
[trans_pot_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_pot_t.md)
are per-transition model probabilities, not calibrated to the transition
demand. This view applies two adjustments (c.f. Mazy, 2022, section
2.5):

1.  Column scaling: each transition's raw potentials are multiplied by
    `rate / mean_potential`, so that their mean matches the target
    transition rate from
    [trans_demand_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_demand_t.md).

2.  Row closure: where the column-scaled probabilities of a coordinate
    point sum to more than 1, all of its values are divided by that sum.
    The implicit "no-change" probability is 1 minus the sum of the
    stored values.

The second step can lower a transition's mean potential below its rate,
if its potentials are concentrated on few cells. The view returns such
values as they are;
[`allocate()`](https://ethzplus.github.io/evoland.plus/dev/reference/allocate.md)
stops with an error.

## Usage

``` r
trans_pot_v(db, id_period_post, id_run = 0L, id_run_trans_pot = id_run)
```

## Arguments

- db:

  An
  [evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  instance

- id_period_post:

  Integer posterior period ID.

- id_run:

  Integer; the run whose demand (`trans_demand_t`) the potentials are
  scaled to.

- id_run_trans_pot:

  Integer; the run whose raw potentials are read, by default the same.

## Value

A
[`data.table::data.table()`](https://rdrr.io/pkg/data.table/man/data.table.html)
with `id_trans`, `id_coord`, `id_period_post` and `value`.
