# Create Predictor Metadata Table

Construct and validate `pred_meta_t` objects, which are used to store
predictor metadata.

## Usage

``` r
as_pred_meta_t(x, ...)

# S3 method for class 'list'
as_pred_meta_t(x, starting_id = 1L, ...)

# S3 method for class 'pred_meta_t'
print(x, ...)
```

## Arguments

- x:

  A table of predictors, or anything
  [`data.table::as.data.table()`](https://rdrr.io/pkg/data.table/man/as.data.table.html)
  turns into one; or a named list of predictor specifications, each a
  list, see examples.

- ...:

  For `as_pred_meta_t()`, passed on to its methods; for
  [`print()`](https://rdrr.io/r/base/print.html), passed to
  [data.table::print.data.table](https://rdrr.io/pkg/data.table/man/print.data.table.html)

- starting_id:

  Integer, the ID of the first predictor of a specification list.

## Value

A data.table of class "pred_meta_t" with columns:

- `id_pred`: Unique ID for each predictor

- `name`: Concise name for use in code and queries, e.g. `distance_road`

- `pretty_name`: Name for plots and output, e.g. *Distance To Closest
  Road*

- `description`: Long description / operationalization

- `orig_format`: Original format, e.g. "100m raster, daily"

- `sources`: Where the data were fetched: list column of data.frames
  with columns `url` and `md5sum`

- `unit`: SI units for physical properties, or more complex descriptors
  like "bed nights/year" as a proxy for touristic activity; `NA` for
  categorical values

- `factor_levels`: List of character vectors, the ordered level labels
  when `data_type` is "factor" or "ordered"

- `data_type`: Factor with levels "int", "float", "bool", "factor",
  "ordered": the type the stored values are cast back to

- `fill_value`: Value of the
  [coords_t](https://ethzplus.github.io/evoland.plus/dev/reference/coords_t.md)
  coordinate points that are not explicitly stored in
  [pred_data_t](https://ethzplus.github.io/evoland.plus/dev/reference/pred_data_t.md)

- `neighbor_relation`: For neighbor predictors: the class counted,
  `id_lulc`, and the bounds of the distance interval, `distance_min` and
  `distance_max`; see
  [neighbor_predictors](https://ethzplus.github.io/evoland.plus/dev/reference/neighbor_predictors.md)

## Methods (by generic)

- `print(pred_meta_t)`: Print an `pred_meta_t` object, passing params to
  data.table print

## Functions

- `as_pred_meta_t(list)`: Numbers the predictors of a specification list
  in their order, from `starting_id`.

## Examples

``` r
as_pred_meta_t(list(
  noise = list(
    unit = "dBa",
    pretty_name = "Maximum noise exposure",
    orig_format = "10m*10m raster",
    description = "daytime & nighttime road & rail noise exposure",
    sources = list(
      list(
        url = "https://example.com/noisedata1.tif",
        md5sum = "a4b9f1c04ee63824f18852bfd1eecbdd"
      ),
      list(
        url = "https://example.com/noisedata2.tif",
        md5sum = "4b782128495b5af8467e2259bd57def2"
      )
    ),
    data_type = "float"
  ),
  distance_to_lake = list(
    unit = "m",
    pretty_name = "Distance to closest lake",
    orig_format = "vector",
    description = "Derived from swissTLM3D",
    sources = list(list(
      url = "https://example.com/dist_to_lake.tif",
      md5sum = "ecb3bcfbf6316c6e7542e20de24f61b7"
    )),
    data_type = "float"
  )
))
#> Predictor Metadata Table
#> Number of predictors: 2
#> Key: <name>
#>    id_pred             name              pretty_name
#>      <int>           <char>                   <char>
#> 1:       2 distance_to_lake Distance to closest lake
#> 2:       1            noise   Maximum noise exposure
#> 8 variables not shown: [description <char>, orig_format <char>, sources <list>, unit <char>, factor_levels <list>, data_type <fctr>, fill_value <char>, neighbor_relation <list>]
```
