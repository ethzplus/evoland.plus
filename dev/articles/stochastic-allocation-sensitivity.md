# Stochastic allocation sensitivity with `runs_t`

*Note: this tutorial assumes that you already know the basic
`evoland.plus` workflow and the concepts of transition potentials,
constrained demand, and patch-based allocation. The preceding tutorial
introduced those ideas; here we focus on some advantages of
evoland-style sensitivity analyses.*

## 1 Why another tutorial?

The default tutorial walks through a single calibration-and-allocation
workflow, ending with one extrapolated realization. That is a good first
contact, but it hides an important property of patch-based allocators:
**once transition demand and transition potentials are fixed, the final
pattern can still vary from run to run because allocation is
stochastic**.

For sensitivity analysis, a single map is therefore not enough. In this
vignette we will:

1.  establish a simple synthetic model,
2.  register 30 allocation realizations in `runs_t`,
3.  allocate exactly one extrapolated period 30 times,
4.  compare each extrapolated realization to the last observed map, and
5.  summarize the results as a **change-frequency heatmap** showing
    where change happens consistently.

This is useful whenever you want to distinguish **structurally robust
change**, i.e. cells that nearly always switch class.

## 2 Setup

``` r

library(evoland.plus)
library(data.table)
library(terra)
```

We create a fresh on-disk database with the land use categories of
[`synthetic_landscape()`](https://ethzplus.github.io/evoland.plus/dev/reference/synthetic_landscape.md),
which simulates a small landscape whose land use changes through a known
process (see
[`?synthetic_landscape`](https://ethzplus.github.io/evoland.plus/dev/reference/synthetic_landscape.md)
and the introductory tutorial). We use a spatial domain of 50 x 50 cells
on a square grid defined in meters, three “observed” periods filled with
the synthetic data, plus a single extrapolated period.

``` r

db <- evoland_db$new(path = "stochastic-sensitivity.evolanddb")

db$lulc_meta_t <- create_lulc_meta_t(
  list(
    forest = list(pretty_name = "Forest"),
    arable = list(pretty_name = "Arable Land"),
    urban = list(pretty_name = "Urban Areas"),
    static = list(pretty_name = "Lake")
  )
)

landscape <- synthetic_landscape(n_periods = 3, n_cells = 50)

db$coords_t <- create_coords_t_square(
  epsg = 3857L,
  extent = terra::ext(landscape$lulc),
  resolution = terra::res(landscape$lulc)[1]
)

db$periods_t <- create_periods_t(
  period_length_str = "P10Y",
  start_observed = "1995-01-01",
  end_observed = "2020-01-01",
  end_extrapolated = "2030-01-01"
)
```

## 3 Synthetic observed data

We transform the synthetic raster stack into `lulc_data_t` records and
attach `id_run = 0L`, which is the reserved base run for observed data.

``` r

lulc_palette <- data.frame(
  value = 1:4,
  color = c("#91B690", "#EB9486", "#F3DE8A", "#CBC6D2")
)
plot(landscape$lulc, nc = 3, col = lulc_palette)
```

![](stochastic-allocation-sensitivity_files/figure-html/synthesize-lulc-1.png)

``` r

db$lulc_data_t <-
  extract_using_coords_t(landscape$lulc, db$coords_t)[,
    .(
      id_run = 0L,
      id_coord,
      id_period = sub(".*[^0-9]", "", layer) |> as.integer(), # "id_period=1" -> 1
      id_lulc = value
    )
  ] |>
  as_lulc_data_t()
```

## 4 Predictors and neighborhoods

The drivers of the synthetic landscape serve as static predictors:
`accessibility` and `site_quality` drive the change, `random_nuisance`
does not.

``` r

plot(landscape$drivers, nc = 3)
```

![](stochastic-allocation-sensitivity_files/figure-html/predictors-1.png)

``` r

drivers_at_coords <- extract_using_coords_t(landscape$drivers, db$coords_t)
for (driver in names(landscape$drivers)) {
  db$add_predictor(
    pred_data_raw = drivers_at_coords[layer == driver, .(id_coord, id_period = 0L, value)],
    name = driver,
    fill_value = 0
  )
}
```

Now we add a simple set of neighbor relations as predictors.

Code

``` r

db$set_neighbors(
  max_distance = 1000,
  distance_breaks = c(0, 300, 1000),
  quiet = TRUE
)
```

Code

``` r

db$generate_neighbor_predictors()
```

Messages

    Computed 659800 neighbor relationships in 1 chunk(s)
    Appended 8 neighbor predictor variables with 42724 data points

## 5 Calibration

### 5.1 Eligible transitions and predictor pruning

Here we subset the number of eligible transitions according to number of
observed transitions. Then we construct a full set of
transition/predictor permutations and use it to estimate each
predictor’s utility for each transition. We then retain the best 3
predictors per transition. These will then be used to train models.

``` r

db$trans_meta_t <- create_trans_meta_t(db)
db$trans_viability_t <- create_trans_viability_t(
  db,
  min_cardinality_abs = 20,
  exclude_anterior = 4 # exclude immutable class
)

db$set_full_trans_preds()
```

    [1] 44

``` r

trans_pred_scored <- db$get_pred_filter_score(
  filter = mlr3filters::FilterImportance$new(
    learner = mlr3::lrn("classif.rpart")
  )
)
```

``` r

# keep the top three per id_trans
trans_pred_scored[,
  is_selected := frank(-importance, ties.method = "first", na.last = TRUE) <= 3,
  by = id_trans
]
db$trans_preds_t <- trans_pred_scored
```

Messages

    Processing 4 transitions...
    Added column(s) to `trans_preds_t`: importance (DOUBLE)

### 5.2 Transition models

Here, we train one single model per transition; see the main tutorial
for an illustration on how to train multiple partials on split samples
to assess their goodness of fit.

``` r

trans_models <- db$fit_full_models(learner = mlr3::lrn("classif.rpart"))
```

``` r

# which transitions produced a usable model (non-null learner_full)? read this
# from the returned object before committing it
modeled_trans <- unique(
  trans_models$id_trans[!vapply(trans_models$learner_full, is.null, logical(1L))]
)

db$trans_models_t <- trans_models
```

Messages

    Fitting full models for 4 transitions...

One subtlety is worth calling out, because it is easy to trip over in a
stochastic setting. Model fitting does not necessarily produce a usable
model for *every* viable transition: a rare transition can fail to train
– for example a `classif.rpart` tree that never splits, or too few
positive cases in the random draw of the synthetic data – in which case
its `learner_full` is left empty (`NULL`). Such a transition would stay
viable yet have no model, and allocation (which predicts a potential for
every viable transition) would then abort with
`No fitted model for viable transition(s): ...`. We keep the viable set
and the fitted models in lockstep by demoting any transition whose full
model did not train, reading the result returned by
[`fit_full_models()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_models_t.md)
directly. The demotion is a row of `trans_viability_t` for the base run,
which every run of the ensemble inherits:

``` r

db$trans_viability_t <-
  db$trans_meta_v()[
    is_viable == TRUE & !id_trans %in% modeled_trans,
    .(id_run = 0L, id_trans, is_viable = FALSE)
  ] |>
  as_trans_viability_t()
```

### 5.3 Transition rates and baseline allocation parameters

We prescribe the transition rates (i.e. share of cells to transition
from one land use to another) for period 4: the rates observed in the
last observed period, carried forward.

``` r

db$trans_rates_t <- db$get_obs_trans_rates()[id_period == 3L][, id_period := 4L][]
db$alloc_params_t <- db$create_alloc_params_t()
```

Messages

    Computing allocation parameters for 4 transitions across 2 periods...
      Processing period 1 -> 2
      Processing period 2 -> 3
    Aggregating parameters across periods...
    Computed allocation parameters for 4 transitions (id_run=0)

## 6 Registering stochastic realizations in `runs_t`

The central idea of this tutorial is that **each stochastic allocation
is a separate run**. We therefore create 30 run records and propagate
the same baseline allocation parameters to each run.

As with all evoland.plus tables, `runs_t` only ensures a minimum set of
columns, so we can add columns when overwriting: a `kind` that documents
the run. `runs_t` also has two columns that
[`allocate()`](https://ethzplus.github.io/evoland.plus/dev/reference/allocate.md)
reads: `rng_seed` seeds each run’s allocation, and
`id_period_eval_start` is the period a run branches off its parent.

``` r

runs_new <-
  data.table(
    id_run = 0:30, # base run 0 & stochastic runs 1:30
    parent_id_run = NA_integer_, # NA for the scenario root
    description = "base",
    kind = "synthetic 'historical' case",
    rng_seed = NA_integer_,
    id_period_eval_start = NA_integer_
  )[
    id_run > 0,
    `:=`(
      parent_id_run = 0L,
      description = paste("stochastic allocation", id_run),
      kind = "allocation sensitivity",
      rng_seed = id_run + 100L,
      id_period_eval_start = 4L # branch off the base run in the first extrapolated period
    )
  ]

db$commit(as_runs_t(runs_new), "runs_t", method = "overwrite")
```

    [1] 31

``` r

runs_out <- db$runs_t[id_run > 0]
run_ids <- runs_out$id_run
```

Note that we do **not** copy the allocation parameters into each run.
Every stochastic run is registered with `parent_id_run = 0`, so the run
lineage lets each one inherit the baseline `alloc_params_t` (and the
rest of the calibration) from run `0` automatically. This guarantees
that **all differences among runs arise from the allocator’s
stochasticity – driven by the per-run `rng_seed` – and not from
differing parameters**.

## 7 Running one extrapolated period 30 times

We only allocate the first extrapolated period. This makes the
comparison easier to interpret: every realization starts from the same
observed state. We pass all runs to
[`allocate()`](https://ethzplus.github.io/evoland.plus/dev/reference/allocate.md)
at once: for each run it allocates the single extrapolated period
(`id_period = 4`) under that run’s `id_run` – which controls both the
lineage that allocation reads from and the `id_run` stamped on the
results it writes – with R’s random number generator seeded from that
run’s `rng_seed` and the period. Each realization can therefore be
replayed from the database alone, and allocating a run again, alone or
with others, gives the same map. Since every run branches off the base
run in period 4 and holds no inputs of its own, all runs share their
parent’s transition potentials and allocation context: both are prepared
once, and each run is allocated on them in turn. With mirai daemons set
(e.g. `mirai::daemons(4)`), the runs are spread over them. Because only
the seed changes between iterations, the resulting maps differ purely
through allocation stochasticity.

``` r

allocate(
  db,
  id_periods = 4, # first extrapolated period
  allocator = alloc_clumpy_spec(),
  select_score = "no.crossval",
  select_maximize = TRUE,
  id_run = run_ids
)
```

Each realization adds a snapshot to the DuckLake catalog, and DuckLake
neither expires snapshots nor merges the small files they leave on its
own. After a batch, checkpoint the database once;
`allocate(checkpoint = TRUE)` does the same at the end of a call, which
suits the last call of a batch. How much a checkpoint discards depends
on the retention set when opening the database (`expire_older_than`,
`delete_older_than`, see
[`?evoland_db`](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)):
left unset, it keeps every snapshot and only compacts the files. Don’t
checkpoint while other processes still allocate into the same database.

``` r

db$checkpoint()
```

## 8 Summarizing stochastic sensitivity

A convenient first summary is binary: for each cell we ask whether its
simulated class differs from the last observed class. Averaging that
binary indicator over 30 realizations gives a **change frequency**
between 0 and 1.

- `0` means the cell never changes.
- `1` means the cell always changes.
- intermediate values indicate uncertainty induced by the allocator.

``` r

# id_run = NULL reads the rows of every run as stored, without following any run's lineage

# 2500 locations x 1 observation = 2500 rows
observed_last <- db$fetch("lulc_data_t", id_run = NULL, where = "id_run = 0 and id_period = 3")[,
  .(id_coord, id_lulc_observed = id_lulc)
]

# 2500 locations * 30 runs = 75000 rows
simulated_extrap <- db$fetch("lulc_data_t", id_run = NULL, where = "id_run > 0 and id_period = 4")[,
  .(id_run, id_coord, id_lulc_simulated = id_lulc)
]

change_maps <-
  simulated_extrap[
    observed_last,
    on = .(id_coord)
  ][,
    .(
      n_changed = sum(id_lulc_simulated != id_lulc_observed) |> as.double(),
      p_changed = mean(id_lulc_simulated != id_lulc_observed),
      observed = id_lulc_observed[1] |> as.double(),
      mode_simulated = id_lulc_simulated |> tabulate() |> which.max() |> as.double()
    ),
    by = .(id_coord)
  ] |>
  data.table::melt(id.vars = "id_coord") |>
  tabular_to_raster(coords = db$coords_minimal, value_col = "value")
```

The chunk above melts these four per-cell summaries into long form and
rasterizes them with
[`tabular_to_raster()`](https://ethzplus.github.io/evoland.plus/dev/reference/util_terra.md),
producing one map layer per statistic. Below we plot the
change-frequency layer as a heatmap.

## 9 Heatmap of stochastic change consistency

``` r

plot(
  change_maps$variable_p_variable_changed,
  main = "Share of runs in which a cell changes class"
)
```

![](stochastic-allocation-sensitivity_files/figure-html/plot-change-frequency-1.png)

The interpretation is straightforward:

- **cooler / lighter cells** are stable under repeated allocation,
- **warmer / darker cells** change consistently and may reflect strong
  transition potential and/or limited competition, and
- **mid-range cells** reveal locations where several cells compete for a
  limited transition demand and small stochastic differences decide
  which ones actually convert.

In other words, this map is not a transition-potential surface. It is a
**realization-frequency surface**.

## 10 Inspecting individual realizations

The aggregate heatmap compresses 30 runs into a single surface. It is
also worth looking at the individual realizations to get an intuition
for how much the allocator actually moves things around from one run to
the next. Rather than printing 30 static panels, we stitch the
realizations into a short looping animation – one frame per run.

``` r

realisation_rasters <-
  simulated_extrap |>
  tabular_to_raster(coords = db$coords_minimal, value_col = "id_lulc_simulated")

# one plot per layer -> one GIF frame per realization
for (i in seq_len(terra::nlyr(realisation_rasters))) {
  plot(
    realisation_rasters[[i]],
    legend = FALSE,
    axes = FALSE,
    mar = c(0.1, 0.1, 0.1, 0.1),
    main = paste0("Realisation ", i, " / ", terra::nlyr(realisation_rasters)),
    col = lulc_palette
  )
}
```

![](stochastic-allocation-sensitivity_files/figure-html/animate-realisations-.gif)

Each frame is one stochastic allocation of the single extrapolated
period.

Even with identical calibration, transition rates, and allocation
parameters, local differences appear across runs. The heatmap above
compresses those differences into a robust summary.

## 11 Optional: class-specific consistency maps

The previous heatmap asked only whether a cell changes at all. You can
build more targeted summaries in the same way. For example, the next
chunk computes the frequency with which a cell becomes `urban`.

``` r

urban_frequency <-
  simulated_extrap[,
    .(
      p_urban = mean(id_lulc_simulated == 3L) # urban id
    ),
    by = .(id_coord)
  ] |>
  tabular_to_raster(db$coords_minimal, value_col = "p_urban")

plot(
  urban_frequency,
  main = "Share of runs in which a cell ends up urban",
)
```

![](stochastic-allocation-sensitivity_files/figure-html/urban-frequency-1.png)

This is often the more policy-relevant view if stakeholders care about a
specific target class rather than generic change.

## 12 What `runs_t` buys you

In a small tutorial like this, we could have stored realizations in ad
hoc objects. Using `runs_t` is better because it scales to more serious
experiments:

- each realization is explicitly registered,
- run-level metadata such as seeds, scenario labels, or parameter sets
  can be stored alongside the simulation,
- downstream summaries can be grouped by run families, and
- the same database structure can later support sensitivity analysis,
  parameter sweeps, or scenario ensembles.

A natural next step would be to combine **between-run stochasticity**
(shown here) with **between-parameter variability** by creating multiple
allocation parameter sets per scenario and multiple stochastic
replicates per parameter set.

Repeated allocation changes the interpretation of the model output:

- one extrapolated map is a **draw**,
- the stack of 30 realizations is an **ensemble**, and
- the heatmap of change frequency is a compact way to communicate
  **where the ensemble is robust and where it is uncertain**.

That makes `runs_t` more than bookkeeping: it becomes the backbone for
uncertainty-aware land use change analysis.
