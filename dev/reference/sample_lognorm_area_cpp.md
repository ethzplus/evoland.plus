# Log-normal patch-area sampler (C++)

Log-normal patch-area sampler (C++)

## Usage

``` r
sample_lognorm_area_cpp(area_mean, area_var)
```

## Arguments

- area_mean:

  Mean patch area (cells), finite and above 0.

- area_var:

  Patch-area variance (cells^2), finite and 0 or more; 0 returns the
  mean, rounded.

## Value

Integer \>= 1.
