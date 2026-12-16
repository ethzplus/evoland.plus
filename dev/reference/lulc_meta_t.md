# Create LULC Metadata Table

Create a `lulc_meta_t` table or rows thereof that meet the schema
requirements. These metadata describe the characteristics of land use
classes.

## Usage

``` r
as_lulc_meta_t(x, ...)

# S3 method for class 'lulc_meta_t'
print(x, nrow = 10, ...)
```

## Arguments

- x:

  A table of land use classes, or anything
  [`data.table::as.data.table()`](https://rdrr.io/pkg/data.table/man/as.data.table.html)
  turns into one; or a named list of land use class specifications, each
  a list, numbered in their order, see examples.

- ...:

  For `as_lulc_meta_t()`, passed on to its methods; for
  [`print()`](https://rdrr.io/r/base/print.html), passed to
  [data.table::print.data.table](https://rdrr.io/pkg/data.table/man/print.data.table.html)

- nrow:

  see
  [data.table::print.data.table](https://rdrr.io/pkg/data.table/man/print.data.table.html)

## Value

A data.table of class "lulc_meta_t" with columns:

- `id_lulc`: Unique ID for each land use class

- `name`: Concise name for use in code and queries, e.g. `forest_dense`

- `pretty_name`: Long name for plots and output, e.g. *Dense/Old Growth
  Forest*

- `description`: Long description / operationalisation

- `src_classes`: List of the source class IDs that are aggregated into
  this class

## Methods (by generic)

- `print(lulc_meta_t)`: Print an lulc_meta_t object, passing params to
  data.table print

## Examples

``` r
as_lulc_meta_t(list(
  forest = list(
    pretty_name = "Dense Forest",
    description = "Mature, dense forest cover",
    src_classes = c(1L, 2L)
  ),
  arable = list(
    pretty_name = "Arable land",
    description = "Non-permanent cropland",
    src_classes = 3:6
  )
))
#> LULC Metadata Table
#> Number of classes: 2
#> Key: <name>
#>    id_lulc   name  pretty_name                description src_classes
#>      <int> <char>       <char>                     <char>      <list>
#> 1:       2 arable  Arable land     Non-permanent cropland     3,4,5,6
#> 2:       1 forest Dense Forest Mature, dense forest cover         1,2
```
