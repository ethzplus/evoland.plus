library(tinytest)

# Helper function to create test rasters
make_test_raster <- function(ncol = 10, nrow = 10, values = NULL) {
  r <- terra::rast(
    ncols = ncol,
    nrows = nrow,
    xmin = 0,
    xmax = ncol,
    ymin = 0,
    ymax = nrow,
    crs = "epsg:4326"
  )

  if (!is.null(values)) {
    terra::values(r) <- values
  }

  r
}

# changed_cells is TRUE where the land use changed, FALSE where it did not, NA where
# either raster is NA
lulc_before <- make_test_raster(values = c(rep(1, 90), rep(NA, 10)))
vals_after <- rep(1, 100)
vals_after[1:20] <- 2
lulc_after <- make_test_raster(values = vals_after)

change <- evoland.plus:::changed_cells(lulc_before, lulc_after)
expect_true(terra::is.bool(change))
expect_equal(
  as.vector(terra::values(change)),
  c(rep(TRUE, 20), rep(FALSE, 70), rep(NA, 10))
)

# only the requested transition counts as change
lulc_mixed1 <- make_test_raster(values = c(rep(1, 30), rep(2, 30), rep(3, 40)))
lulc_mixed2 <- make_test_raster(values = c(rep(2, 30), rep(3, 30), rep(1, 40)))
change_filtered <- evoland.plus:::changed_cells(lulc_mixed1, lulc_mixed2, 1, 2)
expect_equal(terra::global(change_filtered, "sum")[1, 1], 30)
expect_error(evoland.plus:::changed_cells(lulc_mixed1, lulc_mixed2, from_class = 1))

# Test trans_similarity with perfect match
vals_initial <- rep(1, 100)
lulc_initial <- make_test_raster(values = vals_initial)

vals_observed <- rep(1, 100)
vals_observed[1:20] <- 2
lulc_observed <- make_test_raster(values = vals_observed)

lulc_simulated <- lulc_observed

result_trans <- evoland.plus:::trans_similarity(
  initial = lulc_initial,
  observed = lulc_observed,
  simulated = lulc_simulated,
  from_class = 1,
  to_class = 2,
  window_size = 5L
)

expect_equal(result_trans$n_observed, 20)
expect_equal(result_trans$n_simulated, 20)
expect_equal(result_trans$similarity, 1.0, tolerance = 0.001)

# Test trans_similarity with no transitions
lulc_static1 <- make_test_raster(values = rep(1, 100))
lulc_static2 <- make_test_raster(values = rep(1, 100))
lulc_static3 <- make_test_raster(values = rep(1, 100))

result_no_trans <- evoland.plus:::trans_similarity(
  initial = lulc_static1,
  observed = lulc_static2,
  simulated = lulc_static3,
  from_class = 1,
  to_class = 2,
  window_size = 5L
)

expect_equal(result_no_trans$n_observed, 0)
expect_equal(result_no_trans$n_simulated, 0)
expect_true(is.na(result_no_trans$similarity))

# trans_similarity only averages over changed cells, so the unchanged background
# does not inflate it: change placed far from the observed change scores 0
lulc_initial_large <- make_test_raster(nrow = 30, ncol = 30, values = rep(1, 900))
vals_obs_far <- rep(1, 900)
vals_obs_far[1:60] <- 2 # top two rows
vals_sim_far <- rep(1, 900)
vals_sim_far[841:900] <- 2 # bottom two rows
result_far <- evoland.plus:::trans_similarity(
  initial = lulc_initial_large,
  observed = make_test_raster(nrow = 30, ncol = 30, values = vals_obs_far),
  simulated = make_test_raster(nrow = 30, ncol = 30, values = vals_sim_far),
  from_class = 1,
  to_class = 2,
  window_size = 5L
)
expect_equal(result_far$similarity, 0)

# a change displaced by one cell scores the decay at distance 1, in both directions
vals_obs_one <- rep(1, 900)
vals_obs_one[c(315, 615)] <- 2
vals_sim_one <- rep(1, 900)
vals_sim_one[c(316, 616)] <- 2
result_one <- evoland.plus:::trans_similarity(
  initial = lulc_initial_large,
  observed = make_test_raster(nrow = 30, ncol = 30, values = vals_obs_one),
  simulated = make_test_raster(nrow = 30, ncol = 30, values = vals_sim_one),
  from_class = 1,
  to_class = 2,
  window_size = 5L,
  decay_divisor = 2
)
expect_equal(result_one$similarity_observed_to_simulated, exp(-1 / 2))
expect_equal(result_one$similarity_simulated_to_observed, exp(-1 / 2))
expect_equal(result_one$similarity, exp(-1 / 2))

# observed change with no simulated change scores 0 rather than NA
result_missing <- evoland.plus:::trans_similarity(
  initial = lulc_initial_large,
  observed = make_test_raster(nrow = 30, ncol = 30, values = vals_obs_one),
  simulated = lulc_initial_large,
  from_class = 1,
  to_class = 2,
  window_size = 5L
)
expect_equal(result_missing$similarity, 0)
expect_true(is.na(result_missing$similarity_simulated_to_observed))
