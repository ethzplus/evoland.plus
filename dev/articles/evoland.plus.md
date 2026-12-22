# `evoland.plus` tutorial

*Note: This tutorial expects that you already know about geodata and
some central principles of pattern-based land use change modeling.*

This file introduces the `evoland.plus` R package, or `evoland.plus` for
short. `evoland.plus` builds on the idea that land use change can be
predicted from observed change patterns. The likelihood that a location
and its neighbors will change state is called *transition potential* and
is estimated per location. A concrete realization of all possible
transitions (e.g. forest-\>grass, grass-\>forest, etc.) is realized in
an *allocation* across all locations and classes. Because the transition
potential is spatially and temporally autocorrelated, an extrapolation
must be autoregressive.

## Workflow

``` mermaid
---
config:
    flowchart:
        useMaxWidth: true
---
flowchart TD
    subgraph setup[1. Setup]
        direction LR
        domain_categories{{ fa:fa-table-list LULC Categorization}}
        domain_space{{ fa:fa-globe Spatial Domain }}
        domain_time{{ fa:fa-clock Temporal Domain}}
        domain_categories --- domain_space
        domain_space --- domain_time
    end
    setup --> preparation

    subgraph preparation["2. Ingesting Data"]
        direction LR
        predictors@{shape : docs, label: "Spatiotemporal Predictors"}
        lulc_data@{shape : doc, label: " LULC data \n @ {t, t-1, t-2, ...}"}
        ts@{shape : brace, label: " Timesteps: \n t = now \n t-1 = one step in the past \n t+1 = one step in the future"}
        style ts stroke:#ccc, stroke-width:2px
        predictors --- lulc_data
        lulc_data --- ts
    end
    preparation --> calibration

    subgraph calibration["3. Calibration"]
        direction LR
        varsel[Select Features]
        varsel --> markovmods
        markovmods["Train Transition<br> Potential Models"]
        markovmods --> parametrize_alloc
        parametrize_alloc["Estimate Allocation Parameters"]
    end

    calibration --> estimation

    subgraph estimation["4. Prediction + Allocation"]
        direction LR
        evalmodel["`Evaluate Transition Poten Models @ t`"]
        predictions["Transition Potential Maps @ t+1"]
        evalmodel --> predictions
        changes["Allocate projected land use demand <br> (patch / expand)"]
        predictions --> changes
    end

    estimation --> projection
    projection@{shape : terminal, label: "LULC projection\n @ t+1"}
    projection -->|Next iteration with t+1 as t| estimation

    linkStyle 0,1,3,4 stroke-opacity:0

    classDef phase fill:#f9f9f990,stroke:#333,stroke-dasharray:2 4,color:#000000
    classDef data fill:#ddf1d5,stroke:#82b366,color:#000000
    classDef user_input fill:#fff2cc,stroke:#d6b655,color:#000000

    class setup,calibration,preparation,estimation,allocation phase
    class predictors,lulc_data,projection data
    class domain_categories,domain_space,domain_time user_input
```

## 1 Setup

We’ll use the following packages:

``` r

library(evoland.plus)
library(data.table)
library(terra)
```

### 1.1 Creating an `evoland.plus` database

First, we load the package and create an `evoland_db` database object:
unlike most R objects (e.g. `data.frame`), this is a mutable object[^1],
meaning we can alter its state like we would with a Python object. This
nicely mirrors our persistent database on disk.

If there is no directory at `path`, we’ll create a new DB: a
self-contained folder holding a catalog and its data files, with clearly
defined tables. If there *is* a directory, we resume from where we left
off.

``` r

db <- evoland_db$new(path = "firstmodel.evolanddb")
```

Go ahead and print the `db` object. There is already a `runs_t` table,
which holds the base run and will track our [modeling
runs](https://ethzplus.github.io/evoland.plus/dev/reference/runs_t.md).

``` r

db
```

    <evoland_db> Object. Inherits from <ducklake_db>
     | Catalog: sqlite:firstmodel.evolanddb/catalog.sqlite
     | Data Path: firstmodel.evolanddb/data/
     | Read Only: FALSE

    Tables Present:
      runs_t

    DB Methods:
      cached, checkpoint, commit, delete_from, execute, fetch, get_query,
      get_read_expr, get_table_metadata, interpolate_sql, list_tables, next_id,
      row_count, transaction

    Active Bindings:
      coords_minimal, extent, lulc_meta_long_v, pred_sources_v

### 1.2 Defining our model framework

Before we do anything else, let’s declare the framework of our model:

- **Land Use / Cover Categories**: A set of *land use and/or land cover
  classes* between which changes can occur
- **Spatial Domain**: A set of *coordinates*, built from a geographic
  specification
- **Temporal Domain**: A set of *periods*, describing a regular time
  series

#### 1.2.1 LULC Categories

We define our fundamental LULC classes. The `src_classes` field maps the
underlying data source’s classes to our conceptual categories. Real data
sources usually have many more classes than a model needs, so several
source classes are typically aggregated into one model class; the
synthetic data we use below already come with our four classes.

``` r

db$lulc_meta_t <- as_lulc_meta_t(
  list(
    forest = list(
      pretty_name = "Forest",
      description = "Areas with lots of trees",
      src_classes = 1
    ),
    arable = list(
      pretty_name = "Arable Land",
      src_classes = 2
    ),
    urban = list(
      pretty_name = "Urban Areas",
      description = "Where nature goes to die",
      src_classes = 3
    ),
    static = list(
      pretty_name = "Lake",
      description = "Static land use class (except if you're Dutch)",
      src_classes = 4
    )
  )
)
```

#### 1.2.2 Spatial domain

The spatial coordinate points provide the fundamental geographic domain
on which our model will operate. We use a dense square raster, but since
we register individual coordinate points, we could subset these to any
oddly shaped region of interest.

For this tutorial, we do not read real observed data. Instead,
[`synthetic_landscape()`](https://ethzplus.github.io/evoland.plus/dev/reference/synthetic_landscape.md)
simulates a 50 x 50 cell landscape at the origin of Web Mercator
coordinates (EPSG:3857), together with the drivers of its change, over
three periods. Its grid defines our spatial domain.

``` r

landscape <- synthetic_landscape(n_periods = 3, n_cells = 50)

db$coords_t <- as_coords_t(landscape$lulc)
```

You can retrieve coords_t from disk and filter using [`data.table`
semantics](https://raw.githubusercontent.com/rstudio/cheatsheets/master/datatable.pdf):

``` r

db$coords_t[lon == 2950]
```

    Coordinate Table
    longitude (x) range: [2950, 2950]
    latitude  (y) range: [50, 4950]
    Key: <id_coord>
        id_coord   lon   lat
           <int> <num> <num>
     1:       30  2950  4950
     2:       80  2950  4850
     3:      130  2950  4750
     4:      180  2950  4650
     5:      230  2950  4550
    ---
    46:     2280  2950   450
    47:     2330  2950   350
    48:     2380  2950   250
    49:     2430  2950   150
    50:     2480  2950    50

We can also retrieve a minimal representation (id, lat, lon) using an
active binding, i.e. a method tied to the database that dynamically
computes a property when called:

``` r

db$coords_minimal[1:2]
```

    Key: <id_coord>
       id_coord   lon   lat
          <int> <num> <num>
    1:        1    50  4950
    2:        2   150  4950

#### 1.2.3 Temporal domain

We also define our temporal domain. Note that an additional “0th” period
is added at the end of the observed range; this is used for labeling
predictor data as static.

``` r

db$periods_t <- periods_t(
  period_length_str = "P10Y", # 10 year period
  start_observed = "1995-01-01",
  end_observed = "2020-01-01",
  end_extrapolated = "2030-01-01"
)
```

## 2 Ingesting Data

### 2.1 LULC Data

The synthetic landscape changes through a known process, so that the
model has a signal to learn: urban land grows next to existing urban
land where accessibility is high, forest turns into arable land on good
sites next to arable land, and arable land returns to forest on poor,
remote sites next to forest.
[`?synthetic_landscape`](https://ethzplus.github.io/evoland.plus/dev/reference/synthetic_landscape.md)
states the process exactly; the model below does not get to see it, only
the land use and the drivers.

``` r

lulc_colors <- data.frame(value = 1:4, color = c("#91B690", "#EB9486", "#F3DE8A", "#CBC6D2"))
plot(landscape$lulc, nc = 3, col = lulc_colors)
```

![](evoland.plus_files/figure-html/synthetic-lulc-data-1.png)

We now extract the generated values at our coordinates using terra’s
[`extract()`](https://rspatial.github.io/terra/reference/extract.html),
giving us a tabular representation of `id_coord, id_period, src_class`
tuples. In a second step, we join in a long representation of the LULC
metadata, associating `id_lulc` with `src_class`.

``` r

synthetic_at_coords <- extract(landscape$lulc, db$coords_t)

synthetic_joint_meta <-
  synthetic_at_coords[, .(
    id_coord,
    id_period = sub(".*[^0-9]", "", layer) |> as.integer(), # "id_period=1" -> 1
    src_class = value
  )][
    db$lulc_meta_long_v, # map from id_lulc to src_class
    on = .(src_class),
    nomatch = NULL
  ]
```

We now have the LULC data in an almost canonical format. We need to add
information on which `id_run` this data belongs to: run 0 is the base
run, providing observed data (see
[`db$runs_t`](https://ethzplus.github.io/evoland.plus/dev/reference/runs_t.md)
for details). The call to
[`as_lulc_data_t`](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_data_t.md)
ensures that the data we want to insert actually conforms to the form we
are expecting.

``` r

db$lulc_data_t <- as_lulc_data_t(synthetic_joint_meta[, .(
  id_run = 0L, # Base run ID
  id_period,
  id_lulc,
  id_coord
)])
```

Now that we have LULC data in our DB, we can derive data from it,
e.g. we grab a view where a transition occurred, i.e. the anterior and
posterior LULC ID are not the same.

``` r

trans_v(db)[id_lulc_anterior != id_lulc_posterior]
```

         id_period id_lulc_anterior id_lulc_posterior id_coord
             <int>            <int>             <int>    <int>
      1:         3                1                 2        9
      2:         3                2                 3       13
      3:         3                1                 2       17
      4:         3                1                 2       18
      5:         3                2                 1       19
     ---
    372:         3                1                 2     2407
    373:         3                1                 2     2436
    374:         3                1                 3     2458
    375:         2                1                 2     2459
    376:         3                1                 2     2493

### 2.2 Add Predictors and Neighbors

You have seen above how
[`extract()`](https://ethzplus.github.io/evoland.plus/dev/reference/terra_methods.md)
at a `coords_t` transforms a `SpatRaster` into a tabular form. It also
accepts `SpatVector` objects, and the resulting tables need not just be
LULC data: we use it to extract the drivers of the synthetic landscape
as predictors. Two of them, `accessibility` and `site_quality`, drive
the change; `random_nuisance` does not, and a good model should learn to
ignore it.

The drivers do not change over time, so we store them under the static
period `0`.
[`add_predictor()`](https://ethzplus.github.io/evoland.plus/dev/reference/pred_data_t.md)
registers each predictor’s metadata and data in one go. The metadata
holds a `fill_value` used to define what value should be used at a
coordinate point with no explicit data set - e.g. if a square kilometre
does not have a population count set, we can infer that it should be
zero.

``` r

plot(landscape$drivers, nc = 3)
```

![](evoland.plus_files/figure-html/add-predictors-1.png)

``` r

drivers_at_coords <- extract(landscape$drivers, db$coords_t)
for (driver in names(landscape$drivers)) {
  add_predictor(
    db,
    pred_data_raw = drivers_at_coords[layer == driver, .(id_coord, id_period = 0L, value)],
    name = driver,
    fill_value = 0,
    description = "Driver of the synthetic landscape, see ?synthetic_landscape"
  )
}
```

Statistical models like GLMs or random forests lack inherent spatial
concepts, so we explicitly calculate neighborhood relations for each
coordinate to create spatial predictors (e.g., “number of neighboring
forest cells within 100m”). This is done by registering a predictor for
each distance interval and land use category
([`add_predictor_neighbors()`](https://ethzplus.github.io/evoland.plus/dev/reference/neighbor_predictors.md)).
The number of neighbors is not stored, but counted in the LULC data of
the anterior period whenever a model is trained or a transition
potential predicted, so that it follows the land use the simulation
allocates.

``` r

add_predictor_neighbors(db, distance_breaks = c(0, 300, 1000))
```

Messages

    Added 8 neighbor predictor variables

Have a look at the predictor metadata we have defined, it now contains
new rows for the neighbor predictors:

``` r

db$pred_meta_t
```

    Predictor Metadata Table
    Number of predictors: 11
    Key: <name>
        id_pred                    name
          <int>                  <char>
     1:       1           accessibility
     2:       4    id_lulc_1_dist_0_300
     3:       5 id_lulc_1_dist_300_1000
     4:       6    id_lulc_2_dist_0_300
     5:       7 id_lulc_2_dist_300_1000
     6:       8    id_lulc_3_dist_0_300
     7:       9 id_lulc_3_dist_300_1000
     8:      10    id_lulc_4_dist_0_300
     9:      11 id_lulc_4_dist_300_1000
    10:       3         random_nuisance
    11:       2            site_quality
    9 variables not shown: [pretty_name <char>, description <char>, orig_format <char>, sources <list>, unit <char>, factor_levels <list>, data_type <fctr>, fill_value <char>, neighbor_relation <list>]

## 3 Calibration

For consistency across different model packages, `evoland.plus` uses the
[`mlr3`](https://mlr-org.com/) machine learning and statistics
environment. For a hands-on introduction, see [mlr3 by
Example](https://mlr3book.mlr-org.com/chapters/chapter1/introduction_and_overview.html#mlr3-by-example).

### 3.1 Eligible Transitions and Predictor Pruning

`trans_meta_t` lists the observed transitions and how often each
occurred. Which of them are eligible for modeling (*viable*) is stored
separately, in `trans_viability_t`, so that runs can allow or disallow
transitions differently. Here, the defaults of the base run require a
minimum number of observed occurrences and exclude the lake, which
cannot change.
[`trans_meta_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_meta_t.md)
shows the transitions together with their viability.

``` r

db$trans_meta_t <- derive_trans_meta_t(db)
db$trans_viability_t <- derive_trans_viability_t(
  db,
  min_cardinality_abs = 20,
  exclude_anterior = 4 # the lake
)
trans_meta_v(db)
```

    Transition Metadata Table
    Total transition types: 4
    Viable for modeling: 4
    Total observed transitions: 376
    Key: <id_lulc_anterior, id_lulc_posterior>
       id_trans id_lulc_anterior id_lulc_posterior cardinality frequency_rel
          <int>            <int>             <int>       <int>         <num>
    1:        1                1                 2         254    0.67553191
    2:        2                1                 3          31    0.08244681
    3:        3                2                 1          35    0.09308511
    4:        4                2                 3          56    0.14893617
       frequency_abs is_viable
               <num>    <lgcl>
    1:        0.0508      TRUE
    2:        0.0062      TRUE
    3:        0.0070      TRUE
    4:        0.0112      TRUE

Because each transition may be modeled using different predictors (aka
*features*), we start out by setting the `trans_preds_t` table to the
full cross product of viable transitions and predictors. We then carry
out a feature selection step:
[`derive_trans_preds_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_preds_t.md)
with a `filter` scores the selected pairs, here with a variable
[importance
filter](https://mlr3filters.mlr-org.com/reference/mlr_filters_importance.html) -
an [mlr3 Learner](https://mlr3.mlr-org.com/reference/Learner.html) is
passed that returns an importance score for each predictor. We then set
`is_selected` from the score and assign the scored table back to
`db$trans_preds_t`. The assignment is an upsert: it updates the
`is_selected` fields and adds the score column to the DB table for
reporting purposes.

``` r

# set full crossproduct of transitions - predictors
db$trans_preds_t <- derive_trans_preds_t(db)

# return importance scores for each predictor - transition combination
trans_pred_scored <- derive_trans_preds_t(
  db,
  filter = mlr3filters::FilterImportance$new(
    learner = mlr3::lrn("classif.rpart")
  )
)
```

``` r

# deselect the low scorers; keep predictors that couldn't be scored
trans_pred_scored[, is_selected := importance > 5 | is.na(importance)]
db$trans_preds_t <- trans_pred_scored
```

Messages

    Processing 4 transitions...
    Added column(s) to `trans_preds_t`: importance (DOUBLE)

### 3.2 Transition Models

Now we fit partial models using training/validation splits, allowing for
a goodness-of-fit estimation using [mlr3
Measures](https://mlr3book.mlr-org.com/chapters/chapter2/data_and_basic_modeling.html#sec-eval).
We fit a first series of models using a featureless learner, i.e. only
estimating the response from the target variable (did a transition
occur?) probability distribution. We then fit an
[rpart](https://mlr3.mlr-org.com/reference/mlr_learners_classif.rpart.html)
recursive partitioning and regression learner. Next,
[`fit_full_models()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_models_t.md)
reads the partial models stored in `db$trans_models_t`, chooses the best
model for each transition based on goodness of fit, and refits each
chosen model on all available predictor data. Assigning the result back
to db\$trans_models_t stores these full models for the extrapolation
step. The held-out rows are drawn at random here; since land use change
is clustered in space and time, holding out the transitions of the
latest anterior period (`holdout` set to its `id_period`) or spatial
blocks (`holdout = "spatial"`) gives less optimistic scores. On large
domains, `max_train_rows` bounds the rows each learner is trained on.

``` r

db$trans_models_t <- fit_partial_models(
  db,
  learner = mlr3::lrn("classif.featureless"),
  measures = c("classif.auc", "classif.acc"),
  sample_frac = 0.7,
  seed = 666
)
```

``` r

db$trans_models_t <- fit_partial_models(
  db,
  learner = mlr3::lrn("classif.rpart"),
  measures = c("classif.auc", "classif.acc"),
  sample_frac = 0.7,
  seed = 666
)
```

``` r

db$trans_models_t <- fit_full_models(
  db,
  select_score = "classif.auc",
  select_maximize = TRUE
)
```

Messages

    Fitting partial models for 4 transitions...
    Fitting partial models for 4 transitions...
    Fitting full models for 4 transitions...

[`crossval_scores_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_models_v.md)
lists the scores that the selection was based on, using one row per
transition, learner and measure. You can also call on
[`crossval_predictions_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_models_v.md)
to assess each model’s fit on its crossvalidated predictions, or
`trans_models_v` for the underlying
[`mlr3::PredictionClassif`](https://mlr3.mlr-org.com/reference/PredictionClassif.html)
objects, e.g. suitable for
[`mlr3viz::autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html).

``` r

crossval_scores_v(db)
```

        id_run id_trans id_lulc_anterior id_lulc_posterior          learner_id
         <int>    <int>            <int>             <int>              <char>
     1:      0        1                1                 2 classif.featureless
     2:      0        1                1                 2 classif.featureless
     3:      0        1                1                 2       classif.rpart
     4:      0        1                1                 2       classif.rpart
     5:      0        2                1                 3 classif.featureless
     6:      0        2                1                 3 classif.featureless
     7:      0        2                1                 3       classif.rpart
     8:      0        2                1                 3       classif.rpart
     9:      0        3                2                 1 classif.featureless
    10:      0        3                2                 1 classif.featureless
    11:      0        3                2                 1       classif.rpart
    12:      0        3                2                 1       classif.rpart
    13:      0        4                2                 3 classif.featureless
    14:      0        4                2                 3 classif.featureless
    15:      0        4                2                 3       classif.rpart
    16:      0        4                2                 3       classif.rpart
            measure     score
             <char>     <num>
     1: classif.acc 0.8772213
     2: classif.auc 0.5000000
     3: classif.acc 0.8691438
     4: classif.auc 0.6597485
     5: classif.acc 0.9854604
     6: classif.auc 0.5000000
     7: classif.acc 0.9838449
     8: classif.auc 0.9306011
     9: classif.acc 0.9829985
    10: classif.auc 0.5000000
    11: classif.acc 0.9829985
    12: classif.auc 0.5000000
    13: classif.acc 0.9737249
    14: classif.auc 0.5000000
    15: classif.acc 0.9799073
    16: classif.auc 0.7912232

### 3.3 Transition Rates and Allocation Parameters

As a constrained pattern-based model, we need to provide transition
rates to the DinamicaEGO allocator. In a simple approach, we can
extrapolate the trend of each transition’s observed rate:

``` r

db$trans_rates_t <- derive_trans_rates_t(db, method = "trend")
```

A scenario of class areas or shares to reach would instead use
`method = "demand"`, which solves for the rates that get there within
the envelope of the observed ones, see
[`?trans_rates_t`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_rates_t.md).

We estimate allocation parameters, which determine the shape and size of
new patches, respectively which fraction of converted land use is in new
versus expanded patches. This estimation procedure is not unbiased and
hence a single estimate may not be enough: normally, we would perturb
the estimate, write each perturbed set onto an `id_run` of its own, and
identify the best parametrization. For simplicity, we now just take the
estimate for granted;
[`derive_alloc_params_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/alloc_params_t.md)
returns it for the active run, here the base run `id_run=0`.

``` r

db$alloc_params_t <- derive_alloc_params_t(db) # estimated for the active id_run 0
```

Messages

    Computing allocation parameters for 4 transitions across 2 periods...
      Processing period 1 -> 2
      Processing period 2 -> 3
    Aggregating parameters across periods...
    Computed allocation parameters for 4 transitions (id_run=0)

## 4 Prediction + Allocation

For this tutorial, we will use the CLUMPY backend for a self-contained
stochastic allocation that does not require the presence of
[DinamicaEGO](https://ethzplus.github.io/evoland.plus/dev/articles/install-dinamica.md)
as an external solver.

The base run keeps the observed land use, so
[`allocate()`](https://ethzplus.github.io/evoland.plus/dev/reference/allocate.md)
refuses to write to it. Simulations live in [child
runs](https://ethzplus.github.io/evoland.plus/dev/reference/runs_t.md):
here we register run 1, which inherits the data, models, rates and
allocation parameters of run 0 and only holds what it simulates itself.

``` r

db$runs_t <- as_runs_t(rbind(
  db$runs_t,
  list(id_run = 1L, parent_id_run = 0L, description = "CLUMPY, extrapolated trend"),
  fill = TRUE
))

allocate(
  db,
  id_periods = db$periods_t[is_extrapolated == TRUE, id_period], # all extrapolation periods
  allocator = alloc_clumpy_spec(),
  select_score = "classif.auc",
  select_maximize = TRUE,
  id_run = 1L
)
```

Messages

    Allocating with CLUMPY: run 1, periods 4
    Predicting transition potential for 4 transitions
    Predicting transition 1/4 (id_trans=1)
    Predicting transition 2/4 (id_trans=2)
    Predicting transition 3/4 (id_trans=3)
    Predicting transition 4/4 (id_trans=4)
      CLUMPY: run 1, period 3 -> 4
      CLUMPY method: uPAM
      Changed 171 of 2500 cells

Reading run 1 returns the observed periods it inherits together with the
period it simulated.
[`lulc_area_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_area_v.md)
counts the cells of each class per period, and their share of all cells:

``` r

lulc_area_v(db, id_run = 1L)
```

        id_run id_period id_lulc n_cells  share
         <int>     <int>   <int>   <int>  <num>
     1:      1         1       1    1104 0.4416
     2:      1         1       2    1026 0.4104
     3:      1         1       3     300 0.1200
     4:      1         1       4      70 0.0280
     5:      1         2       1     959 0.3836
     6:      1         2       2    1129 0.4516
     7:      1         2       3     342 0.1368
     8:      1         2       4      70 0.0280
     9:      1         3       1     854 0.3416
    10:      1         3       2    1189 0.4756
    11:      1         3       3     387 0.1548
    12:      1         3       4      70 0.0280
    13:      1         4       1     785 0.3140
    14:      1         4       2    1211 0.4844
    15:      1         4       3     434 0.1736
    16:      1         4       4      70 0.0280

[`trans_rates_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_rates_v.md)
compares the transition rates the allocation was given, here the
extrapolated trend, with the rates it realized:

``` r

trans_rates_v(db, id_run = 1L)
```

        id_run id_period id_trans count_demanded rate_demanded count_realized
         <int>     <int>    <int>          <int>         <num>          <int>
     1:      1         2        1            143    0.12952899            143
     2:      1         2        2             15    0.01358696             15
     3:      1         2        3             13    0.01267057             13
     4:      1         2        4             27    0.02631579             27
     5:      1         3        1            111    0.11574557            111
     6:      1         3        2             16    0.01668405             16
     7:      1         3        3             22    0.01948627             22
     8:      1         3        4             29    0.02568645             29
     9:      1         4        1             NA    0.10325164             88
    10:      1         4        2             NA    0.02047360             17
    11:      1         4        3             NA    0.02986086             36
    12:      1         4        4             NA    0.02507160             30
        rate_realized
                <num>
     1:    0.12952899
     2:    0.01358696
     3:    0.01267057
     4:    0.02631579
     5:    0.11574557
     6:    0.01668405
     7:    0.01948627
     8:    0.02568645
     9:    0.10304450
    10:    0.01990632
    11:    0.03027754
    12:    0.02523129

### 4.1 Visualization

Finally, we lay the observed and simulated land use of run 1 out as a
`SpatRaster` to visualize it.

``` r

labels <- db$periods_t[
  id_period != 0,
  paste0(year(start_date), " to ", year(end_date))
]
plot_maps <-
  db$fetch("lulc_data_t", id_run = 1L) |>
  as_lulc_data_t() |>
  rast(coords = db$coords_t, meta = db$lulc_meta_t) |>
  setNames(labels)

plot(plot_maps)
```

![](evoland.plus_files/figure-html/visualization-cats-1.png)

Due to the extrapolated transition rates, the last step shows a similar
difference as exists between the first three periods. We can also show
the cumulative difference like so:

``` r

changes <-
  c(
    ifel(plot_maps[[1]] != plot_maps[[2]], plot_maps[[2]], NA),
    ifel(plot_maps[[1]] != plot_maps[[3]], plot_maps[[3]], NA),
    ifel(plot_maps[[1]] != plot_maps[[4]], plot_maps[[4]], NA)
  ) |>
  categories(
    layer = 0,
    value = db$lulc_meta_t[order(id_lulc), .(id = id_lulc, name = paste("Posterior:", pretty_name))]
  ) |>
  setNames(paste("Period 1 to", 2:4))

plot(changes)
```

![](evoland.plus_files/figure-html/visualization-changes-1.png)

[^1]: Specifically, we’re creating an R6 object instead of an S3 or S4
    one. This is called “encapsulated object oriented programming”
    (cf. [Advanced R](https://adv-r.hadley.nz/r6.html)) and you might
    know it from Python (e.g. `pandas_df.drop_duplicates()`).
