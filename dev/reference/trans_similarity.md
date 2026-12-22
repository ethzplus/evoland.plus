# Fuzzy similarity of one transition, on rasters

Fuzzy similarity of one transition, on rasters

## Usage

``` r
trans_similarity(
  initial,
  observed,
  simulated,
  from_class,
  to_class,
  window_size = 11L,
  use_exp_decay = TRUE,
  decay_divisor = 2
)
```

## Arguments

- initial, observed, simulated:

  SpatRasters of land use on the same grid: the initial, observed and
  simulated states

- from_class, to_class:

  Integer, the classes before and after the transition

- window_size:

  Integer, size of the moving window in cells (must be odd). Default 11.
  It must not exceed twice the number of rows or columns of the grid.

- use_exp_decay:

  Logical, use exponential decay? Default TRUE.

- decay_divisor:

  Numeric, attenuation factor. Default 2.

## Value

A list with `n_observed`, `n_simulated`, `similarity`,
`similarity_observed_to_simulated` and
`similarity_simulated_to_observed`, see
[`trans_similarity_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_similarity_v.md).
