# Create Predictor Data Table

Construct and validate a `pred_data_t` objects, which are used to store
predictor data. Different data types (float, int, bool) have different
subclasses (pred_data_t_float, ...). Neighbor predictors are not stored,
see
[neighbor_predictors](https://ethzplus.github.io/evoland.plus/dev/reference/neighbor_predictors.md).

## Usage

``` r
as_pred_data_t(x)

# S3 method for class 'pred_data_t'
print(x, nrow = 10, ...)

pred_data_available_v(self)

pred_wide_train_v(
  self,
  private,
  id_trans,
  id_pred,
  id_period_anterior = NULL,
  id_run = 0L
)

pred_wide_predict_v(self, id_trans, id_period_anterior, id_run = 0L)

set_pred_coltypes(result, pred_meta_t)

add_predictor(
  self,
  private,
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

- self, :

  [evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  instance to query

- private:

  The private fields of `self`

- id_trans:

  Integer transition ID, see
  [trans_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/trans_meta_t.md)

- id_pred:

  Optional integer vector of predictor IDs to include; if missing, use
  all predictor IDs from
  [pred_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/pred_meta_t.md)

- id_period_anterior:

  Scalar integerish of anterior period ID, i.e. we get the predictors
  that explain the processes over the next N years

- id_run:

  Integer; the run the predictor data are written under

- result:

  data.table with predictor columns named `id_pred_{n}`

- pred_meta_t:

  see
  [pred_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/pred_meta_t.md)

- pred_data_raw:

  data.table with columns id_coord, id_period, and value (predictor
  value); the data type of the value is stored in
  [pred_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/pred_meta_t.md)

- name:

  Character scalar, unique name of predictor. If already present in
  `pred_meta_t`, the predictor keeps its `id_pred`: its metadata is
  updated, and its data is upserted, so values at coordinates and
  periods not in `pred_data_raw` remain.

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

  opt. Character scalar. Long description / operationalisation

- orig_format:

  opt. Character scalar. Original format description

- sources:

  opt. list of lists: each list containing one `url` and a `md5sum`
  field, see
  [`create_pred_meta_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/pred_meta_t.md)
  and
  [`download_and_verify()`](https://ethzplus.github.io/evoland.plus/dev/reference/util_download.md)

- unit:

  opt. Character scalar. SI unit for physical properties, or more
  complex descriptors like "bed nights/year" as a proxy for touristic
  activity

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

data.table with columns id_coord, id_period, did_transition (bool), and
one column per predictor (`id_pred_{n}`), ordered by id_coord and
id_period_anterior so that subsampling and order-sensitive learners
replay

## Methods (by generic)

- `print(pred_data_t)`: Print a pred_data_t object, passing params to
  data.table print

## Functions

- `pred_data_available_v()`: Check if predictor data is complete, i.e.
  each entry in
  [pred_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/pred_meta_t.md)
  is either present in period 0 or for all other periods for a given
  run. Neighbor predictors are left out, see
  [neighbor_predictors](https://ethzplus.github.io/evoland.plus/dev/reference/neighbor_predictors.md).

- `pred_wide_train_v()`: Get transitions along with their predictor data
  in a wide data.table

- `pred_wide_predict_v()`: Get predictor data in a wide data.table for
  transition potential prediction (cols `id_coord, id_pred_{n}`)

- `set_pred_coltypes()`: In-place casting of predictor columns to their
  correct data types based on pred_meta_t; also fills NA values with
  fill_value from pred_meta_t if specified

- `add_predictor()`: Add a predictor to the database, given a data.table
  with columns `id_coord`, `id_period`, and `value` (predictor value),
  under `id_run`.
