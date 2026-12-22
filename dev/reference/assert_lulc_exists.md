# Check that runs have land use for the given periods

Errors if a run is not in
[runs_t](https://ethzplus.github.io/evoland.plus/dev/reference/runs_t.md),
or if its lineage holds no LULC data for a period, which a query would
silently leave out.

## Usage

``` r
assert_lulc_exists(db, id_run, id_period)
```

## Arguments

- db:

  An
  [evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  instance

- id_run:

  Integer vector of runs, each read through its lineage

- id_period:

  Integer vector, the periods that every run needs

## Value

`NULL`, invisibly
