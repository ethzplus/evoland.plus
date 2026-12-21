# Land Use Area per Run and Period

This is currently a bit of a misnomer: it shows the *number* of cells of
each land use class plus its *share* of all cells per run and period.
Each run reads
[lulc_data_t](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_data_t.md)
through its lineage, so it also reports the periods it inherits from its
ancestors. Because coordinate points in
[coords_t](https://ethzplus.github.io/evoland.plus/dev/reference/coords_t.md)
do not currently carry per-coordinate surface areas, we simply return
counts. Because a
[coords_t](https://ethzplus.github.io/evoland.plus/dev/reference/coords_t.md)
with a regular tiling (e.g. square raster) in a projected CRS has an
equal area per tile, these counts can be converted to absolute areas.
Irregular domains or grids in a geographic CRS whose cells differ in
area are not sensibly supported yet.

For
[coords_t](https://ethzplus.github.io/evoland.plus/dev/reference/coords_t.md)
built from a raster in a projected CRS, the area is `n_cells` times the
square of the `resolution` attribute of `db$coords_minimal`.

## Usage

``` r
lulc_area_v(db, id_run = NULL)
```

## Arguments

- db:

  An
  [evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  instance

- id_run:

  Optional integer vector of run IDs; `NULL` (default) reads every run.

## Value

A
[`data.table::data.table()`](https://rdrr.io/pkg/data.table/man/data.table.html)
with `id_run`, `id_period`, `id_lulc`, `n_cells` and `share`, one row
per class that occurs in a run's period.
