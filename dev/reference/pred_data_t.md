# Create Predictor Data Table

Construct and validate `pred_data_t` objects, which store predictor
data. Neighbor predictors are not stored, see
[neighbor_predictors](https://ethzplus.github.io/evoland.plus/dev/reference/neighbor_predictors.md).

## Usage

``` r
as_pred_data_t(x)

# S3 method for class 'pred_data_t'
print(x, nrow = 10, ...)

pred_data_available_v(db)

add_predictor(
  db,
  pred_data_raw,
  name,
  fill_value,
  pretty_name = name,
  description = NA_character_,
  orig_format = NA_character_,
  sources = list(),
  unit = NA_character_,
  id_run = 0L
)
```

## Arguments

- x:

  Coercible to data.table

- nrow:

  see
  [data.table::print.data.table](https://rdrr.io/pkg/data.table/man/print.data.table.html)

- ...:

  passed to
  [data.table::print.data.table](https://rdrr.io/pkg/data.table/man/print.data.table.html)

- db:

  An
  [evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  instance

- pred_data_raw:

  data.table with columns id_coord, id_period, and value (predictor
  value); the data type of the value is stored in
  [pred_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/pred_meta_t.md)

- name:

  Character scalar, unique name of predictor. If already present in
  `pred_meta_t`, the predictor keeps its `id_pred`: its metadata is
  updated, and its data is upserted, so values at coordinates and
  periods not in `pred_data_raw` remain. A factor must keep the levels
  of the stored data.

- fill_value:

  Value to use for coordinates registered in
  [coords_t](https://ethzplus.github.io/evoland.plus/dev/reference/coords_t.md)
  but not in the provided `pred_data_raw`. e.g. where no known
  population is registered, assume pop. 0. For a factor variable, this
  could be a base case, e.g. for different nature reserve types, this
  could be the "not in a reserve" type.

- pretty_name:

  opt. Character scalar, friendly name for plots/output

- description:

  opt. Character scalar. Long description / operationalization

- orig_format:

  opt. Character scalar. Original format description

- sources:

  opt. A table with the columns `url` and `md5sum`, or a list of lists
  with these two fields, see
  [`as_pred_meta_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/pred_meta_t.md)
  and
  [`download_and_verify()`](https://ethzplus.github.io/evoland.plus/dev/reference/util_download.md)

- unit:

  opt. Character scalar. SI unit for physical properties, or more
  complex descriptors like "bed nights/year" as a proxy for touristic
  activity

- id_run:

  Integer; the run the predictor data are written under

## Value

A data.table of class "pred_data_t" with columns:

- `id_run`: Foreign key to
  [runs_t](https://ethzplus.github.io/evoland.plus/dev/reference/runs_t.md)

- `id_period`: Foreign key to
  [periods_t](https://ethzplus.github.io/evoland.plus/dev/reference/periods_t.md)

- `id_pred`: Foreign key to
  [pred_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/pred_meta_t.md)

- `id_coord`: Foreign key to
  [coords_t](https://ethzplus.github.io/evoland.plus/dev/reference/coords_t.md)

- `value`: Predictor value, stored as double and cast back through
  [pred_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/pred_meta_t.md)

## Details

A coordinate point without a row takes the predictor's `fill_value`, see
[pred_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/pred_meta_t.md).
A run inherits predictor data per predictor and period, see
[runs_t](https://ethzplus.github.io/evoland.plus/dev/reference/runs_t.md).
Its own rows for a predictor in a period replace all of the ancestor's:
a point they leave out takes the `fill_value`, not the ancestor's value.

[`print()`](https://rdrr.io/r/base/print.html): Print a pred_data_t
object, passing params to data.table print

`pred_data_available_v()`: A diagnostic: check if predictor data is
complete, i.e. each entry in
[pred_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/pred_meta_t.md)
is either present in period 0 or for all other periods for a given run.
Neighbor predictors are left out, see
[neighbor_predictors](https://ethzplus.github.io/evoland.plus/dev/reference/neighbor_predictors.md).

`add_predictor()`: Add a predictor to the database, given a data.table
with columns `id_coord`, `id_period`, and `value` (predictor value),
under `id_run`.
