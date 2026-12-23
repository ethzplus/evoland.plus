# Package index

## Setup

The land use classes, the spatial domain and the periods, the same for
every run.

- [`as_lulc_meta_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_meta_t.md)
  [`print(`*`<lulc_meta_t>`*`)`](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_meta_t.md)
  : Create LULC Metadata Table
- [`as_coords_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/coords_t.md)
  [`print(`*`<coords_t>`*`)`](https://ethzplus.github.io/evoland.plus/dev/reference/coords_t.md)
  : Coordinate Tables
- [`as_periods_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/periods_t.md)
  [`periods_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/periods_t.md)
  [`print(`*`<periods_t>`*`)`](https://ethzplus.github.io/evoland.plus/dev/reference/periods_t.md)
  : Create Period Table

## Data

Observed land use and the predictors of its change.

- [`as_lulc_data_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_data_t.md)
  [`print(`*`<lulc_data_t>`*`)`](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_data_t.md)
  : Create LULC Data Table
- [`lulc_area_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_area_v.md)
  : Land Use Area per Run and Period
- [`as_pred_meta_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/pred_meta_t.md)
  [`print(`*`<pred_meta_t>`*`)`](https://ethzplus.github.io/evoland.plus/dev/reference/pred_meta_t.md)
  : Create Predictor Metadata Table
- [`as_pred_data_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/pred_data_t.md)
  [`print(`*`<pred_data_t>`*`)`](https://ethzplus.github.io/evoland.plus/dev/reference/pred_data_t.md)
  [`pred_data_available_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/pred_data_t.md)
  [`add_predictor()`](https://ethzplus.github.io/evoland.plus/dev/reference/pred_data_t.md)
  : Create Predictor Data Table
- [`pred_wide_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/pred_wide_v.md)
  : Predictors in Wide Format
- [`add_predictor_neighbors()`](https://ethzplus.github.io/evoland.plus/dev/reference/neighbor_predictors.md)
  [`neighbor_counts_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/neighbor_predictors.md)
  : Neighbor Predictors
- [`extract(`*`<SpatRaster>`*`,`*`<coords_t>`*`)`](https://ethzplus.github.io/evoland.plus/dev/reference/terra_methods.md)
  [`extract(`*`<SpatVector>`*`,`*`<coords_t>`*`)`](https://ethzplus.github.io/evoland.plus/dev/reference/terra_methods.md)
  [`rast(`*`<ducklake_db_t>`*`)`](https://ethzplus.github.io/evoland.plus/dev/reference/terra_methods.md)
  [`rast(`*`<lulc_data_t>`*`)`](https://ethzplus.github.io/evoland.plus/dev/reference/terra_methods.md)
  [`rast(`*`<pred_data_t>`*`)`](https://ethzplus.github.io/evoland.plus/dev/reference/terra_methods.md)
  [`rast(`*`<trans_pot_t>`*`)`](https://ethzplus.github.io/evoland.plus/dev/reference/terra_methods.md)
  : Convert between tables and terra objects
- [`download_and_verify()`](https://ethzplus.github.io/evoland.plus/dev/reference/util_download.md)
  : Utilities to download and manage files
- [`synthetic_landscape()`](https://ethzplus.github.io/evoland.plus/dev/reference/synthetic_landscape.md)
  : Synthetic land use with a known change process

## Calibration

Which transitions to model, with which predictors, and the models of
their potential.

- [`trans_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_v.md)
  : Land Use Transitions
- [`as_trans_meta_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_meta_t.md)
  [`derive_trans_meta_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_meta_t.md)
  [`print(`*`<trans_meta_t>`*`)`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_meta_t.md)
  [`trans_meta_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_meta_t.md)
  : Create Transition Metadata Table
- [`as_trans_viability_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_viability_t.md)
  [`derive_trans_viability_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_viability_t.md)
  [`print(`*`<trans_viability_t>`*`)`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_viability_t.md)
  : Create Transition Viability Table
- [`as_trans_preds_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_preds_t.md)
  [`print(`*`<trans_preds_t>`*`)`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_preds_t.md)
  [`derive_trans_preds_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_preds_t.md)
  : Create Transition-Predictor Relationship Table
- [`as_trans_models_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_models_t.md)
  [`fit_partial_models()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_models_t.md)
  [`fit_full_models()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_models_t.md)
  [`print(`*`<trans_models_t>`*`)`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_models_t.md)
  : Transition Models Table
- [`trans_models_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_models_v.md)
  [`crossval_scores_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_models_v.md)
  [`crossval_predictions_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_models_v.md)
  : Transition Models and Their Cross-Validation Results
- [`as_trans_pot_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_pot_t.md)
  [`print(`*`<trans_pot_t>`*`)`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_pot_t.md)
  [`predict_trans_pot()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_pot_t.md)
  : Create Transition Potential Table

## Allocation

How much land changes in each period, and where.

- [`as_trans_demand_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_demand_t.md)
  [`derive_trans_demand_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_demand_t.md)
  [`print(`*`<trans_demand_t>`*`)`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_demand_t.md)
  [`trans_rate_areas()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_demand_t.md)
  : Create Transition Demand Table
- [`trans_rates_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_rates_v.md)
  : Demanded and Realized Transition Rates
- [`trans_rate_bounds()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_rates_solver.md)
  [`trans_rate_reachability()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_rates_solver.md)
  : Demand-driven transition rate solver
- [`trans_rate_lp`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_rate_lp.md)
  : R6 Class for the Demand-Driven Transition Rate Program
- [`as_alloc_params_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/alloc_params_t.md)
  [`print(`*`<alloc_params_t>`*`)`](https://ethzplus.github.io/evoland.plus/dev/reference/alloc_params_t.md)
  [`derive_alloc_params_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/alloc_params_t.md)
  : Create Allocation Parameters Table
- [`trans_pot_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_pot_v.md)
  : Allocation-Ready Transition Potentials
- [`allocate()`](https://ethzplus.github.io/evoland.plus/dev/reference/allocate.md)
  [`allocate_one_period()`](https://ethzplus.github.io/evoland.plus/dev/reference/allocate.md)
  : Allocate land use change
- [`map_evoland()`](https://ethzplus.github.io/evoland.plus/dev/reference/map_evoland.md)
  : Run a worker on each item, in parallel where possible
- [`alloc_greedy_spec()`](https://ethzplus.github.io/evoland.plus/dev/reference/alloc_greedy_spec.md)
  : Greedy (rank-and-fill) allocator
- [`alloc_clumpy_spec()`](https://ethzplus.github.io/evoland.plus/dev/reference/alloc_clumpy_spec.md)
  : CLUMPY Allocator
- [`alloc_dinamica_spec()`](https://ethzplus.github.io/evoland.plus/dev/reference/alloc_dinamica_spec.md)
  : Dinamica EGO allocator
- [`check_dinamica()`](https://ethzplus.github.io/evoland.plus/dev/reference/util_dinamica.md)
  : Dinamica Utility Functions

## Evaluation

Simulated against observed change, and summaries of ensembles.

- [`figure_of_merit_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/figure_of_merit_v.md)
  : Figure of merit of simulated land use change
- [`lulc_agreement_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_agreement_v.md)
  : Agreement of simulated and observed land use
- [`brier_score_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/brier_score_v.md)
  : Brier score of ensembles of simulated land use
- [`toc_auc_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/toc_auc_v.md)
  : AUC of the Total Operating Characteristic of ensembles of simulated
  land use
- [`change_frequency_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/change_frequency_v.md)
  : Change frequency of ensembles of simulated land use
- [`lulc_crosstab_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_crosstab_v.md)
  : Cross-tabulation of land use between two periods
- [`validation`](https://ethzplus.github.io/evoland.plus/dev/reference/validation.md)
  : Validation of simulated land use change
- [`trans_similarity_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_similarity_v.md)
  : Fuzzy similarity of simulated and observed transitions

## Database

The database, its runs and its tables.

- [`evoland_db`](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  :

  `evoland_db` - R6 Class for lulc data management

- [`ducklake_db`](https://ethzplus.github.io/evoland.plus/dev/reference/ducklake_db.md)
  : R6 Base Class for DuckLake-Backed Storage

- [`as_ducklake_db_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/as_ducklake_db_t.md)
  : Coerce to a table that ducklake_db can commit

- [`as_runs_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/runs_t.md)
  [`print(`*`<runs_t>`*`)`](https://ethzplus.github.io/evoland.plus/dev/reference/runs_t.md)
  : Create Runs Table
