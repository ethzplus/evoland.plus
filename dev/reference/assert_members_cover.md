# Check that every member run covers every scored cell

Errors if a run has no LULC data of its own for `id_period_post`, or
misses scored cells.

## Usage

``` r
assert_members_cover(coverage, id_period_post)
```

## Arguments

- coverage:

  The "coverage" result of `brier_score.sql` or `toc_auc.sql`

- id_period_post:

  Integer, the period of the simulated LULC data

## Value

`coverage`, invisibly
