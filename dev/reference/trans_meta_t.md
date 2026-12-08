# Create Transition Metadata Table

Creates a trans_meta_t table based on observed land use transitions in
the LULC data: one row per observed transition type, with how often it
was observed. The table is the same for all runs: `id_trans` identifies
a pair of anterior and posterior classes in every run. Whether a
transition is viable for modelling is stored per run in
[trans_viability_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_viability_t.md);
`db$trans_meta_v(id_run)` returns this table with the viability resolved
for a run, in a column `is_viable`.

## Usage

``` r
as_trans_meta_t(x)

create_trans_meta_t(db, id_run = 0L)

# S3 method for class 'trans_meta_t'
print(x, nrow = 10, ...)

trans_meta_v(self, id_run = 0L)
```

## Arguments

- x:

  A list or data.frame coercible to a trans_meta_t object.

- db:

  An
  [evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  instance

- id_run:

  Integer, the run whose land use data (`create_trans_meta_t()`) or
  viability overrides (`trans_meta_v()`) are read, through its lineage

- nrow:

  see
  [data.table::print.data.table](https://rdrr.io/pkg/data.table/man/print.data.table.html)

- ...:

  passed to
  [data.table::print.data.table](https://rdrr.io/pkg/data.table/man/print.data.table.html)

- self:

  An
  [evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  instance

## Value

A data.table of class "trans_meta_t" with columns:

- `id_trans`: Unique ID for each transition

- `id_lulc_anterior`: Foreign key to
  [lulc_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_meta_t.md),
  the class before the transition

- `id_lulc_posterior`: Foreign key to
  [lulc_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_meta_t.md),
  the class after the transition

- `cardinality`: How many times this transition was observed

- `frequency_rel`: Frequency relative to all observed transitions

- `frequency_abs`: Frequency relative to all coordinate points

## Details

The usual workflow derives both tables from the observed transitions:

    db$trans_meta_t <- create_trans_meta_t(db)
    db$trans_viability_t <- create_trans_viability_t(db, min_cardinality_abs = 5L)

## Methods (by generic)

- `print(trans_meta_t)`: Print a trans_meta_t object, passing params to
  data.table print

## Functions

- `create_trans_meta_t()`: Calculate the transition metadata from the
  transitions observed in the land use data of a run
  (`db$trans_v(id_run)`). `id_trans` numbers the transitions in the
  order of their classes.

- `trans_meta_v()`: The transition metadata with `is_viable` resolved
  for a run, see
  [trans_viability_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_viability_t.md)
