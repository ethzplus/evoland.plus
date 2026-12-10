# Create Reporting Table

The reporting table holds information handy for writing out reports
(tables, graphs...).
[evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)`$new()`
fills it when a database is opened: the named arguments given to it,
defaults for a report's name and creator on first opening, and when and
by whom the database was last opened.

## Usage

``` r
as_reporting_t(x)
```

## Arguments

- x:

  A list or data.frame coercible to a data.table

## Value

A data.table of class "reporting_t" with columns:

- `key`: Unique character key

- `value`: Value as character
