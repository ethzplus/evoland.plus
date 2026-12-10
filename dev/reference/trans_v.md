# Land Use Transitions

The land use transitions between consecutive periods, derived from
[lulc_data_t](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_data_t.md):
one row per coordinate point and period, with its class in the previous
period (`id_lulc_anterior`) and in the period itself
(`id_lulc_posterior`). It joins every period of the land use with
itself, so it reads the lineage of one run rather than every run at
once.

## Usage

``` r
trans_v(db, id_run = 0L)
```

## Arguments

- db:

  An
  [evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  instance

- id_run:

  Integer; the run whose land use is read, through its lineage.

## Value

A
[`data.table::data.table()`](https://rdrr.io/pkg/data.table/man/data.table.html)
with `id_period`, `id_lulc_anterior`, `id_lulc_posterior` and
`id_coord`.
