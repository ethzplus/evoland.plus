# Run a worker on each item, in parallel where possible

Apply a worker function to each item, on mirai daemons when they are set
and serially otherwise, and return the results once all items are done.
The workflow steps run their work through it; call it directly to run a
worker of your own on the database.

Turn parallelism on with
[`mirai::daemons()`](https://mirai.r-lib.org/reference/daemons.html),
e.g. `mirai::daemons(4)`, and off with `mirai::daemons(0)`; nothing else
changes. With daemons set for `compute`, each daemon opens one
connection to the same catalog and data files as `parent_db` and reuses
it for every item it is given; evoland.plus must be installed where the
daemons run. DuckDB on each daemon gets an equal share of its machine's
cores, so that the daemons together do not oversubscribe it. Without
daemons, the worker gets `parent_db` itself. Workers must not rely on
anything but the item and the database: an item carries the run it is
for.

## Usage

``` r
map_evoland(items, worker_fun, parent_db, compute = "default", ...)
```

## Arguments

- items:

  A list of items to iterate over

- worker_fun:

  A function to apply to each item, with signature
  `worker_fun(item, db, ...)`.

- parent_db:

  An
  [evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  instance: passed to the worker in the serial case, and giving the
  catalog and data path the daemons connect to otherwise, read-only if
  it is.

- compute:

  Name of the mirai compute profile to run on, see
  [`mirai::daemons()`](https://mirai.r-lib.org/reference/daemons.html).
  The default profile, `"default"`, runs serially while it has no
  daemons; any other profile must have daemons set. `NULL` always runs
  serially.

- ...:

  Additional arguments passed to `worker_fun`.

## Value

A list of results
