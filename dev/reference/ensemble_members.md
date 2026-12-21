# Members of ensembles of runs

Members of ensembles of runs

## Usage

``` r
ensemble_members(ensembles)
```

## Arguments

- ensembles:

  Named list of integer vectors, or an integer vector for a single
  ensemble, see
  [`brier_score_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/brier_score_v.md)

## Value

A data.table with one row per member run: `ensemble` (the name, or the
position of an unnamed ensemble), `ensemble_position` and `id_run`
