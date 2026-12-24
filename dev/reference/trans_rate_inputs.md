# Preparing the inputs of the transition rate solver

Unit conversion and label normalization that happen before any program
is built. The program itself is in
[trans_rate_lp](https://ethzplus.github.io/evoland.plus/dev/reference/trans_rate_lp.md).

## Usage

``` r
rate_bounds(obs_rates, periods, trans_meta, include_persistence = TRUE)

rescale_trans_rate(rate, from_length, to_length)

canonical_shapes(shapes)
```

## Arguments

- obs_rates:

  A
  [trans_demand_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_demand_t.md)
  table of observed rates for a single `id_run`.

- periods:

  A
  [periods_t](https://ethzplus.github.io/evoland.plus/dev/reference/periods_t.md)
  table, used for the true period lengths.

- trans_meta:

  A
  [trans_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_meta_t.md)
  table with `is_viable`, defining the full set of transitions and their
  viability.

- include_persistence:

  Whether to reconstruct the `i -> i` diagonal as `1 - sum(rate)` over
  all transitions out of `i`. The diagonal is not part of
  [trans_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_meta_t.md)
  but the LP needs it; without it, persistence is left unbounded.

- rate:

  Numeric vector, the rates of all transitions out of one class in one
  period.

- from_length, to_length:

  Period lengths, in the same unit.

- shapes:

  A data.table with `id_lulc` and `shape`.

## Value

`rescale_trans_rate()` returns rates for a period of `to_length`.

`canonical_shapes()` returns `shapes` with canonical labels, `NA` where
unset.

## Functions

- `rate_bounds()`: The rate bounds of
  [`trans_rate_bounds()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_rates_solver.md),
  from tables.

- `rescale_trans_rate()`: Rescale the transition rates out of one class
  between period lengths. The share of the class that persists,
  `1 - sum(rate)`, compounds over time, so a rate observed over 12 years
  is not comparable to one over 10. The rest of the class is divided
  among the transitions in proportion to their rates, so that the
  rescaled rates and the persistence still sum to 1.

- `canonical_shapes()`: Normalize elicited trajectory shape labels.
