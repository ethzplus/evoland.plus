# Package index

## All functions

- [`alloc_clumpy_spec()`](https://ethzplus.github.io/evoland.plus/dev/reference/alloc_clumpy_spec.md)
  : CLUMPY Allocator

- [`alloc_dinamica_spec()`](https://ethzplus.github.io/evoland.plus/dev/reference/alloc_dinamica_spec.md)
  : Dinamica EGO allocator

- [`alloc_greedy_spec()`](https://ethzplus.github.io/evoland.plus/dev/reference/alloc_greedy_spec.md)
  : Greedy (rank-and-fill) allocator

- [`allocate()`](https://ethzplus.github.io/evoland.plus/dev/reference/allocate.md)
  [`allocate_one_period()`](https://ethzplus.github.io/evoland.plus/dev/reference/allocate.md)
  : Allocate land use change

- [`calc_transition_similarity()`](https://ethzplus.github.io/evoland.plus/dev/reference/calc_transition_similarity.md)
  : Compute fuzzy similarity of differences for transition validation

- [`calculate_class_stats_cpp()`](https://ethzplus.github.io/evoland.plus/dev/reference/calculate_class_stats_cpp.md)
  : Calculate class statistics (patch metrics) for a raster matrix.

- [`as_coords_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/coords_t.md)
  [`print(`*`<coords_t>`*`)`](https://ethzplus.github.io/evoland.plus/dev/reference/coords_t.md)
  [`create_coords_t_square()`](https://ethzplus.github.io/evoland.plus/dev/reference/coords_t.md)
  : Coordinate Tables

- [`distance_neighbors_chunked_cpp()`](https://ethzplus.github.io/evoland.plus/dev/reference/distance_neighbors_chunked_cpp.md)
  : Neighbours within a distance, handed out in chunks of complete
  neighbourhoods

- [`ducklake_db`](https://ethzplus.github.io/evoland.plus/dev/reference/ducklake_db.md)
  : R6 Base Class for DuckLake-Backed Storage

- [`evoland_db`](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  :

  `evoland_db` - R6 Class for lulc data management

- [`get_evoland_db_read_expr()`](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db_util.md)
  [`map_evoland()`](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db_util.md)
  :

  Utility functions and methods for `evoland_db`

- [`evoland_db_views`](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db_views.md)
  [`lulc_meta_long_v`](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db_views.md)
  [`pred_sources_v`](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db_views.md)
  [`trans_v`](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db_views.md)
  [`coords_minimal`](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db_views.md)
  [`adjusted_trans_pot_v`](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db_views.md)
  : Views on the evoland.plus data model

- [`as_lulc_meta_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_meta_t.md)
  [`create_lulc_meta_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_meta_t.md)
  [`print(`*`<lulc_meta_t>`*`)`](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_meta_t.md)
  : Create LULC Metadata Table

- [`as_neighbors_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/neighbors_t.md)
  [`print(`*`<neighbors_t>`*`)`](https://ethzplus.github.io/evoland.plus/dev/reference/neighbors_t.md)
  [`set_neighbors()`](https://ethzplus.github.io/evoland.plus/dev/reference/neighbors_t.md)
  [`generate_neighbor_predictors()`](https://ethzplus.github.io/evoland.plus/dev/reference/neighbors_t.md)
  [`upsert_new_neighbors()`](https://ethzplus.github.io/evoland.plus/dev/reference/neighbors_t.md)
  : Create Neighbors Table

- [`as_periods_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/periods_t.md)
  [`create_periods_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/periods_t.md)
  [`print(`*`<periods_t>`*`)`](https://ethzplus.github.io/evoland.plus/dev/reference/periods_t.md)
  : Create Period Table

- [`as_pred_meta_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/pred_meta_t.md)
  [`create_pred_meta_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/pred_meta_t.md)
  [`print(`*`<pred_meta_t>`*`)`](https://ethzplus.github.io/evoland.plus/dev/reference/pred_meta_t.md)
  : Create Predictor Metadata Table

- [`as_runs_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/runs_t.md)
  [`print(`*`<runs_t>`*`)`](https://ethzplus.github.io/evoland.plus/dev/reference/runs_t.md)
  : Create Runs Table

- [`synthetic_landscape()`](https://ethzplus.github.io/evoland.plus/dev/reference/synthetic_landscape.md)
  : Synthetic land use with a known change process

- [`as_trans_meta_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_meta_t.md)
  [`create_trans_meta_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_meta_t.md)
  [`print(`*`<trans_meta_t>`*`)`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_meta_t.md)
  [`trans_meta_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_meta_t.md)
  : Create Transition Metadata Table

- [`as_trans_models_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_models_t.md)
  [`fit_partial_models()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_models_t.md)
  [`fit_full_models()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_models_t.md)
  [`print(`*`<trans_models_t>`*`)`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_models_t.md)
  [`get_crossval_plots()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_models_t.md)
  : Create Transition Models Table

- [`as_trans_pot_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_pot_t.md)
  [`print(`*`<trans_pot_t>`*`)`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_pot_t.md)
  [`predict_trans_pot()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_pot_t.md)
  : Calculate Transition Potential

- [`as_trans_preds_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_preds_t.md)
  [`print(`*`<trans_preds_t>`*`)`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_preds_t.md)
  [`set_full_trans_preds()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_preds_t.md)
  [`get_pred_filter_score()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_preds_t.md)
  : Create Transition-Predictor Relationship Table

- [`trans_rate_bounds()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_rates_solver.md)
  [`trans_rate_reachability()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_rates_solver.md)
  [`solve_trans_rates()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_rates_solver.md)
  : Demand-driven transition rate solver

- [`as_trans_viability_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_viability_t.md)
  [`create_trans_viability_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_viability_t.md)
  [`print(`*`<trans_viability_t>`*`)`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_viability_t.md)
  : Create Transition Viability Table

- [`validate()`](https://ethzplus.github.io/evoland.plus/dev/reference/util.md)
  [`` `%||%` ``](https://ethzplus.github.io/evoland.plus/dev/reference/util.md)
  [`pluck_wildcard()`](https://ethzplus.github.io/evoland.plus/dev/reference/util.md)
  [`ensure_dir()`](https://ethzplus.github.io/evoland.plus/dev/reference/util.md)
  [`require_suggested()`](https://ethzplus.github.io/evoland.plus/dev/reference/util.md)
  [`print_rowwise_yaml()`](https://ethzplus.github.io/evoland.plus/dev/reference/util.md)
  [`cast_dt_col()`](https://ethzplus.github.io/evoland.plus/dev/reference/util.md)
  : evoland.plus utility functions

- [`check_dinamica()`](https://ethzplus.github.io/evoland.plus/dev/reference/util_dinamica.md)
  [`exec_dinamica()`](https://ethzplus.github.io/evoland.plus/dev/reference/util_dinamica.md)
  [`run_alloc_dinamica()`](https://ethzplus.github.io/evoland.plus/dev/reference/util_dinamica.md)
  [`process_dinamica_script()`](https://ethzplus.github.io/evoland.plus/dev/reference/util_dinamica.md)
  : Dinamica Utility Functions

- [`download_and_verify()`](https://ethzplus.github.io/evoland.plus/dev/reference/util_download.md)
  : Utilities to download and manage files

- [`extract_using_coords_t()`](https://ethzplus.github.io/evoland.plus/dev/reference/util_terra.md)
  [`tabular_to_raster()`](https://ethzplus.github.io/evoland.plus/dev/reference/util_terra.md)
  : evoland.plus utility functions to work with terra objects

- [`validation`](https://ethzplus.github.io/evoland.plus/dev/reference/validation.md)
  : Validation of simulated land use change
