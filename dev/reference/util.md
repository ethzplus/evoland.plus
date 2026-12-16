# evoland.plus utility functions

Internal helpers: validation, argument fallbacks, list access, files,
printing and casting.

## Usage

``` r
validate(x, ...)

x %||% y

pluck_wildcard(lst, ...)

ensure_dir(dir)

require_suggested(package, purpose)

print_rowwise_yaml(df)

cast_dt_col(x, colname, type, levels = NULL)
```

## Arguments

- x:

  For `validate()`, the object to validate; for `x %||% y`, the
  left-hand side value; for `cast_dt_col()`, the data.table, modified by
  reference.

- ...:

  For `validate()`, passed to methods; for `pluck_wildcard()`, the
  indices, with `NA` to match all elements at that level.

- y:

  Right-hand side value (fallback)

- lst:

  The list to index into

- dir:

  Directory path to ensure exists

- package:

  Name of the suggested package

- purpose:

  What the package is needed for, completing "is required to ..."

- df:

  A data.frame or data.table to print

- colname:

  Name of the column

- type:

  one of "int", "float", "bool", "char", "date", "factor"

- levels:

  Optional character vector of factor levels (only used when type =
  "factor")

## Value

`pluck_wildcard()`: the indexed result, which may be a single element or
a list of elements

## Functions

- `validate()`: Provides an S3 validation generic

- `x %||% y`: Null coalescing operator

- `pluck_wildcard()`: Pluck with wildcard support

- `ensure_dir()`: Ensure that a directory exists; return its argument
  for pipeability

- `require_suggested()`: Require a package that evoland.plus only
  suggests, failing with an actionable message rather than with the one
  R gives for a missing namespace

- `print_rowwise_yaml()`: Print a dataframe in a row-wise yaml style

- `cast_dt_col()`: Cast a data.table column; invisibly returns x
