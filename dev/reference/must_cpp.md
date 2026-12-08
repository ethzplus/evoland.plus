# Multinomial Sampling Test (MuST) in C++

The draw of
[`allocate_clumpy_cpp()`](https://ethzplus.github.io/evoland.plus/dev/reference/allocate_clumpy_cpp.md),
one row at a time.

## Usage

``` r
must_cpp(P, states)
```

## Arguments

- P:

  Numeric matrix (n_cells x n_states) of finite probabilities, 0 or
  more; each row should sum to ~1 (include the "stay" column).

- states:

  Integer vector of length `ncol(P)` giving the state id of each column.

## Value

Integer vector of length `nrow(P)` with the sampled state per cell. One
uniform is drawn from R's generator per row, so
[`set.seed()`](https://rdrr.io/r/base/Random.html) fixes the result. A
row summing above 1 is rescaled to sum to 1, with one warning for all
such rows.
