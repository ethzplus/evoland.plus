# Coerce to a table that ducklake_db can commit

Coerces an object to a data.table, by reference, and adds the attributes
that
[ducklake_db](https://ethzplus.github.io/evoland.plus/dev/reference/ducklake_db.md)
reads when committing it: which columns are keys, map columns and
partition columns. Use it to commit a table that has no `as_*_t()`
constructor.

## Usage

``` r
as_ducklake_db_t(
  x,
  class_name = character(),
  key_cols = NULL,
  alternate_key_cols = NULL,
  map_cols = NULL,
  partition_cols = NULL
)
```

## Arguments

- x:

  A data.frame or list coercible to a data.table

- class_name:

  Optional class name to prepend before "ducklake_db_t". Used to create
  more specific subclasses.

- key_cols:

  Optional character vector. Used for data.table's
  [data.table::setkey](https://rdrr.io/pkg/data.table/man/setkey.html)
  and used by
  [ducklake_db](https://ethzplus.github.io/evoland.plus/dev/reference/ducklake_db.md)
  to determine which columns to use for upsert operations. Together with
  `alternate_key_cols`, these are used to define uniqueness constraints.

- alternate_key_cols:

  Optional character vector. These are used in conjunction with
  `key_cols` to define uniqueness constraints, but are not used for
  upsert operations. Example: numeric primary key whose distinctness is
  identical to a character primary key column, but upsert operations
  should be based on the character key, leaving the
  character\<-\>numeric mapping intact.

- map_cols:

  Optional character vector. Used to coerce columns to DuckDB's MAP
  type, used to store named unnested lists from R.

- partition_cols:

  Optional character vector. Used to specify columns for hive style
  partitioning of the data files.

## Value

`x` as a data.table of class `c(class_name, "ducklake_db_t")`
