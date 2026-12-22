# Create LULC Data Table

Creates an `lulc_data_t` table and validates that it matches the schema.
To lay it out as a raster, use `terra::rast(x, coords = db$coords_t)`,
see
[terra_methods](https://ethzplus.github.io/evoland.plus/dev/reference/terra_methods.md).

## Usage

``` r
as_lulc_data_t(x)

# S3 method for class 'lulc_data_t'
print(x, nrow = 10, ...)
```

## Arguments

- x:

  An object that can be passed to
  [`data.table::setDT()`](https://rdrr.io/pkg/data.table/man/setDT.html)

- nrow:

  see
  [data.table::print.data.table](https://rdrr.io/pkg/data.table/man/print.data.table.html)

- ...:

  passed to
  [data.table::print.data.table](https://rdrr.io/pkg/data.table/man/print.data.table.html)

## Value

A data.table of class "lulc_data_t" with columns:

- `id_run`: Foreign key to
  [runs_t](https://ethzplus.github.io/evoland.plus/dev/reference/runs_t.md)

- `id_coord`: Foreign key to
  [coords_t](https://ethzplus.github.io/evoland.plus/dev/reference/coords_t.md)

- `id_lulc`: Foreign key to
  [lulc_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_meta_t.md)

- `id_period`: Foreign key to
  [periods_t](https://ethzplus.github.io/evoland.plus/dev/reference/periods_t.md)

## Details

A run inherits LULC data per period, see
[runs_t](https://ethzplus.github.io/evoland.plus/dev/reference/runs_t.md).
Its own rows for a period replace all of the ancestor's, so store each
period with every coordinate point.
