# Choosing an allocator

*Note: this how-to guide continues the [getting-started
tutorial](https://ethzplus.github.io/evoland.plus/dev/articles/evoland.plus.md):
it starts from the tutorial’s database with the transition rates and
allocation parameters in place, and allocates the extrapolated period
with each allocator.*

*Allocation* places the demanded quantity of change in space: for each
period, it turns the land use at the start of the period (the *anterior*
land use) into the land use at its end (the *posterior* land use),
following the transition potentials.
[`allocate()`](https://ethzplus.github.io/evoland.plus/dev/reference/allocate.md)
does this with one of three allocators, which read the same potentials
and rates; they differ in how they place the change. Which one to use
depends on the question:

- **CLUMPY**
  ([`alloc_clumpy_spec()`](https://ethzplus.github.io/evoland.plus/dev/reference/alloc_clumpy_spec.md),
  the default) draws one random realization per call, without bias: over
  many realizations, every cell changes as often as its transition
  potential prescribes (Mazy 2022,
  [sec. 3.4](https://doi.org/10.70675/57bd7118z5620z4b3bz9540z3498f40c4ce3);
  Mazy & Longaretti 2023,
  [sec. 4.2](https://doi.org/10.1016/j.envsoft.2023.105706)). Use it for
  ensembles, i.e. for questions about where change is likely and how
  uncertain the projection is; the [stochastic allocation
  sensitivity](https://ethzplus.github.io/evoland.plus/dev/articles/stochastic-allocation-sensitivity.md)
  tutorial shows how to summarize them.
- **Greedy**
  ([`alloc_greedy_spec()`](https://ethzplus.github.io/evoland.plus/dev/reference/alloc_greedy_spec.md))
  gives each transition the cells of highest potential, the same on
  every call. Use it as a deterministic baseline, e.g. for single-run
  scores such as the figure of merit, which reward concentrating change
  on the most probable cells.
- **Dinamica EGO**
  ([`alloc_dinamica_spec()`](https://ethzplus.github.io/evoland.plus/dev/reference/alloc_dinamica_spec.md))
  runs the expander and patcher of [Dinamica
  EGO](https://dinamicaego.com/) as an external program. Use it to
  compare with studies done in Dinamica EGO.

|  | CLUMPY | Greedy | Dinamica EGO |
|----|----|----|----|
| Quantity of change | met on average where every transition changes single cells, otherwise to within one patch | met exactly, unless a transition runs out of cells with a positive potential | computed by Dinamica EGO from the rates |
| Patch parameters read from `alloc_params_t` | `mean_patch_size`, `patch_size_variance`, `patch_elongation` | none | `frac_expander`, `mean_patch_size`, `patch_size_variance`, `patch_elongation` |
| Replay | from the run’s `rng_seed` | not needed | not possible, Dinamica EGO draws its own seed |
| Needs | nothing beyond the package | nothing beyond the package | [Dinamica EGO](https://ethzplus.github.io/evoland.plus/dev/articles/install-dinamica.md) on Linux x86-64 |

## One run per allocation

Each allocation goes into a run of its own, which branches off the base
run 0 in the extrapolated period and inherits its potentials, rates and
allocation parameters. `evoland.plus` does not record the allocator, so
the run’s `description` does. CLUMPY gets three runs: two with the
tutorial’s allocation parameters and different seeds, and one with
larger patches that may merge. Dinamica EGO gets a run only where
[`check_dinamica()`](https://ethzplus.github.io/evoland.plus/dev/reference/util_dinamica.md)
finds it.

``` r

has_dinamica <- length(check_dinamica(quiet = TRUE)$required) == 0L
id_period_post <- db$periods_t[is_extrapolated == TRUE, min(id_period)]
id_period_ant <- id_period_post - 1L

runs <- rowwiseDT(
  id_run=, description=                , rng_seed=,
  1L,      "CLUMPY, seed 1"            , 1L,
  2L,      "CLUMPY, seed 2"            , 2L,
  3L,      "CLUMPY, patches of 8 cells", 3L,
  4L,      "Greedy"                    , NA,
  5L,      "Dinamica EGO"              , NA
)[, `:=`(parent_id_run = 0L, id_period_eval_start = id_period_post)][has_dinamica | id_run != 5L]
db$runs_t <- as_runs_t(rbind(db$runs_t, runs, fill = TRUE))
db$runs_t
```

    Run metadata table
    Number of runs: 5
    Key: <id_run>
       id_run parent_id_run                description rng_seed
        <int>         <int>                     <char>    <int>
    1:      0            NA                       Base       NA
    2:      1             0             CLUMPY, seed 1        1
    3:      2             0             CLUMPY, seed 2        2
    4:      3             0 CLUMPY, patches of 8 cells        3
    5:      4             0                     Greedy       NA
       id_period_eval_start
                      <int>
    1:                   NA
    2:                    4
    3:                    4
    4:                    4
    5:                    4

The tutorial estimated patches of about one cell from its data. Run 3
gets allocation parameters of its own, which override the base run’s:
patches of 8 cells on average, with a standard deviation of 4 cells. On
the 50 x 50 grid, the smallest transition demands 17 cells, so much
larger patches would leave it one or two patches, and overshoot its
demand by up to one of them.

``` r

db$alloc_params_t <- db$alloc_params_t[id_run == 0L][,
  `:=`(id_run = 3L, mean_patch_size = 8, patch_size_variance = 16)
]
```

``` r

allocate_into <- function(id_run, allocator) {
  allocate(
    db,
    id_periods = id_period_post,
    allocator = allocator,
    select_score = "classif.auc",
    select_maximize = TRUE,
    id_run = id_run
  )
}
allocate_into(1:2, alloc_clumpy_spec())
allocate_into(3L, alloc_clumpy_spec(avoid_aggregation = FALSE))
allocate_into(4L, alloc_greedy_spec())
```

``` r

allocate_into(5L, alloc_dinamica_spec())
```

Dinamica EGO was not available where this page was rendered, so it is
not part of the comparison below.

## Where the change goes

The last observed land use, and the land use each run allocated for the
extrapolated period:

``` r

lulc <- rbind(
  db$fetch("lulc_data_t", where = glue::glue("id_period = {id_period_ant}")),
  db$fetch(
    "lulc_data_t",
    id_run = NULL, # each run's own rows, without its lineage
    where = glue::glue("id_period = {id_period_post} and id_run > 0")
  )
) |>
  as_lulc_data_t()
lulc_rast <- rast(lulc, coords = db$coords_t) |>
  setNames(c("Observed", runs$description))

plot_with_legend <- function(x) {
  plot(
    x,
    col = lulc_colors, # from the tutorial
    nc = 3,
    legend = FALSE,
    axes = FALSE,
    mar = c(2.5, 0.5, 1.5, 0.5)
  )
  # one legend for all panels, below them
  par(fig = c(0, 1, 0, 1), new = TRUE, mar = c(0, 0, 0, 0))
  plot.new()
  legend(
    "bottom",
    legend = db$lulc_meta_t[order(id_lulc), pretty_name],
    fill = lulc_colors$color,
    horiz = TRUE,
    bty = "n"
  )
}
plot_with_legend(lulc_rast)
```

![](allocators_files/figure-html/plot-land-use-1.png)

Only the changed cells show the differences:

``` r

changes <- ifel(lulc_rast[[-1]] != lulc_rast[[1]], lulc_rast[[-1]], NA)
plot_with_legend(changes)
```

![](allocators_files/figure-html/plot-changes-1.png)

With the tutorial’s one-cell patches, CLUMPY scatters the change, and
the two seeds place it on different cells. With patches of 8 cells, the
same potentials give fewer, compact patches. Greedy puts it into compact
fronts, and the strip along the upper edge comes from ties: the
tutorial’s models give each transition only a few distinct potentials,
greedy breaks ties by `id_coord`, and `id_coord` runs row by row from
the top. Run again, greedy gives the same land use, and CLUMPY with the
same seed does too.

## How much changes

The demanded quantity of each transition is `round(rate * n_anterior)`
cells, see
[`?allocate`](https://ethzplus.github.io/evoland.plus/dev/reference/allocate.md).
Against it, the cells each allocation changed, from
[`lulc_crosstab_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_crosstab_v.md):

``` r

demanded <-
  db$trans_demand_t[id_period == id_period_post][
    trans_meta_v(db),
    on = "id_trans",
    nomatch = NULL
  ][
    db$fetch("lulc_data_t", where = glue::glue("id_period = {id_period_ant}"))[,
      .(n_anterior = .N),
      by = .(id_lulc_anterior = id_lulc)
    ],
    on = "id_lulc_anterior",
    nomatch = NULL
  ][, .(id_lulc_anterior, id_lulc_posterior, demanded = round(rate * n_anterior))]

runs$id_run |>
  lapply(\(run) {
    lulc_crosstab_v(db, id_period_ant, id_period_post, id_run_anterior = run)[,
      description := runs[id_run == run, description]
    ]
  }) |>
  rbindlist() |>
  dcast(id_lulc_anterior + id_lulc_posterior ~ description, value.var = "n_cells") |>
  merge(demanded, by = c("id_lulc_anterior", "id_lulc_posterior"))
```

    Key: <id_lulc_anterior, id_lulc_posterior>
       id_lulc_anterior id_lulc_posterior CLUMPY, patches of 8 cells CLUMPY, seed 1
                  <int>             <int>                      <int>          <int>
    1:                1                 2                         88             88
    2:                1                 3                         18             17
    3:                2                 1                         40             36
    4:                2                 3                         41             30
       CLUMPY, seed 2 Greedy demanded
                <int>  <int>    <num>
    1:             88     88       88
    2:             17     17       17
    3:             36     36       36
    4:             30     30       30

Greedy and the one-cell CLUMPY runs meet the demand exactly. With
patches of 8 cells, CLUMPY grows patches until the demand is used up, so
it exceeds the demand by less than the last patch;
[`?alloc_clumpy_spec`](https://ethzplus.github.io/evoland.plus/dev/reference/alloc_clumpy_spec.md)
lists the warnings it gives where it falls short.

## Patches

The patches of changed cells, counted with
[`terra::patches()`](https://rspatial.github.io/terra/reference/patches.html)
by edge adjacency, the adjacency CLUMPY grows patches by:

``` r

as.list(changes) |>
  setNames(names(changes)) |>
  lapply(\(x) {
    patch_sizes <- patches(x, directions = 4, values = TRUE) |> freq()
    data.table(
      n_patches = nrow(patch_sizes),
      mean_cells = mean(patch_sizes$count),
      max_cells = max(patch_sizes$count)
    )
  }) |>
  rbindlist(idcol = "description")
```

                      description n_patches mean_cells max_cells
                           <char>     <int>      <num>     <num>
    1:             CLUMPY, seed 1       170   1.005882         2
    2:             CLUMPY, seed 2       167   1.023952         2
    3: CLUMPY, patches of 8 cells        34   5.500000        21
    4:                     Greedy        70   2.442857        25

With the tutorial’s parameters, CLUMPY grows patches of about one cell
and keeps the patches of one transition apart
(`avoid_aggregation = TRUE`, the default). With patches of 8 cells and
`avoid_aggregation = FALSE`, patches may touch and merge, which gives
the largest CLUMPY patches; most stay below 8 cells, because a patch
stops growing where its anterior class runs out, and the tutorial’s
landscape is fragmented. Greedy has no patch geometry; its change clumps
where cells of high or tied potential lie next to each other.

## Agreement between allocations

Without observed land use for the extrapolated period, the evaluation
views can still compare allocations with each other.
[`figure_of_merit_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/figure_of_merit_v.md)
takes the greedy run, the deterministic baseline, as reference: `hits`
counts the changed cells that another run changed to the same class, and
`figure_of_merit_null` is the figure of merit expected if the same
quantities were placed at random.

``` r

figure_of_merit_v(
  db,
  id_period_ant,
  id_period_post,
  id_run_reference = 4L,
  id_run_simulated = runs[id_run != 4L, id_run]
)[, .(id_run, hits, figure_of_merit, figure_of_merit_null)]
```

       id_run  hits figure_of_merit figure_of_merit_null
        <int> <int>           <num>                <num>
    1:      1    48       0.1655172           0.03458001
    2:      2    45       0.1520270           0.03458001
    3:      3    36       0.1118012           0.03428138

Each CLUMPY realization shares more change with greedy than random
placement would, as CLUMPY changes cells of high potential most often
and greedy takes these first, but it shares little: a single realization
is one plausible land use, and only an ensemble shows where change is
likely. The realization with larger patches shares less, since only a
patch’s starting cell is drawn from the potentials, and its other cells
follow them only where they vary little over the patch.

## Further options

- [`alloc_clumpy_spec()`](https://ethzplus.github.io/evoland.plus/dev/reference/alloc_clumpy_spec.md)
  sets the distribution of patch areas, whether patches of one
  transition may touch, and how often the probabilities are updated; see
  its help page.
- `alloc_greedy_spec(arbitration = "ordered", order = )` lets the
  transitions take their cells one after the other, in the given
  priority, instead of in one joint ranking. This is the Ordered
  procedure of Fuchs et
  al. ([2013](https://doi.org/10.5194/bg-10-1543-2013)), as in lulcc,
  with transitions in place of land use classes. Either way, ties in
  potential are broken by `id_trans` and `id_coord`, which is arbitrary.
- Dinamica EGO’s realizations cannot be replayed: it draws its own seed,
  and DinamicaConsole takes no seed value (see
  [`?alloc_dinamica_spec`](https://ethzplus.github.io/evoland.plus/dev/reference/alloc_dinamica_spec.md)).
  Where it is not installed, the [Docker
  container](https://github.com/ethzplus/rocker-geospatial-dinamica/)
  provides it.
