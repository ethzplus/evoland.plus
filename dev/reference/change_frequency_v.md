# Change frequency of ensembles of simulated land use

Summarizes where an ensemble of simulated land use changes. Either shows
the share of its runs that put each cell in a class other than its
anterior class in the reference run. If `id_lulc_posterior` is not
`NULL`, returns the share of runs that put the cell in that class. The
reference run's land use is read through its lineage, the members' only
from their own rows of
[lulc_data_t](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_data_t.md),
as in
[`brier_score_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/brier_score_v.md).

## Usage

``` r
change_frequency_v(
  db,
  id_period_anterior,
  id_period_post,
  id_run_reference,
  ensembles,
  id_lulc_posterior = NULL
)
```

## Arguments

- db:

  An
  [evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  instance

- id_period_anterior:

  Integer, period of the initial LULC data

- id_period_post:

  Integer vector, periods of the simulated LULC data

- id_run_reference:

  Integer, run holding the initial and observed LULC data

- ensembles:

  Named list of integer vectors, the runs of each ensemble, each listed
  once; or an integer vector for a single ensemble. Unnamed ensembles
  are named by their position.

- id_lulc_posterior:

  Integer, optional: count the runs that put a cell in this class,
  instead of those that changed it.

## Value

A
[ducklake_db_t](https://ethzplus.github.io/evoland.plus/dev/reference/as_ducklake_db_t.md)
table, so that
[terra::rast()](https://ethzplus.github.io/evoland.plus/dev/reference/terra_methods.md)
can lay it out, with one row per `ensemble`, `id_period_post`,
`id_coord`. `n_members` holds the runs of the ensemble that hold LULC
data of their own for the cell. `share` holds the share of those runs
that changed the cell, or put it in `id_lulc_posterior`; a share of 0
means that no run did. A cell has no row where the share cannot be
computed: it is missing from the reference run's anterior land use, or
no member holds it.
