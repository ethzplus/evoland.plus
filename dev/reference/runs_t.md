# Create Runs Table

Creates a runs_t table that stores the identities, hierarchy, and
description of runs. Defaults to a table with one row with the base
`id_run := 0`. Runs are a feature that allows one to label data that is
either overriding base data (e.g. predictors being used for forecasting)
or produced by a specific model experiment (e.g. a given allocation of
land use change given a set of transition potential models and
allocation parameters). A run without a parent is a root run and is
intended to hold observed LULC data;
[`allocate()`](https://ethzplus.github.io/evoland.plus/dev/reference/allocate.md)
only writes to runs that have a parent.

## Usage

``` r
as_runs_t(x)

# S3 method for class 'runs_t'
print(x, nrow = 10, ...)
```

## Arguments

- x:

  A list or data.frame coercible to a data.table

- nrow:

  see
  [data.table::print.data.table](https://rdrr.io/pkg/data.table/man/print.data.table.html)

- ...:

  passed to
  [data.table::print.data.table](https://rdrr.io/pkg/data.table/man/print.data.table.html)

## Value

A data.table of class "runs_t" with columns:

- `id_run`: Unique ID for each run; 0 is the base run

- `parent_id_run`: The run this run inherits data from; `NA` for a root
  run

- `description`: Human-readable description of the run

- `rng_seed`: Seed for the run's allocation, see
  [`allocate()`](https://ethzplus.github.io/evoland.plus/dev/reference/allocate.md);
  `NA` for none

- `id_period_eval_start`: First period the run allocates itself, i.e.
  where it branches off its parent, see
  [`allocate()`](https://ethzplus.github.io/evoland.plus/dev/reference/allocate.md);
  `NA` for none

## Details

Like any evoland.plus table, `runs_t` takes columns beyond the ones
listed below, e.g. to document how a run was made (its allocator, model
selection, ...): add them to the table you assign or commit.

## Methods (by generic)

- `print(runs_t)`: Print a runs_t object, passing params to data.table
  print

## Reading through the lineage

The lineage of a run is the run itself, its parent, the parent's parent,
and so on. Tables are inherited in slices, e.g. one period of
[lulc_data_t](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_data_t.md).
A run reads each slice from the closest run in its lineage that holds
it.

This includes the land use a run has allocated. A run that has allocated
an observed period, as in a hindcast, reads its simulated land use for
that period instead of the observations. Transitions, rates, allocation
parameters, predictor scores and models derived for this run are then
calibrated on simulated land use. To calibrate on the observations,
derive them for the run that holds the observations.
