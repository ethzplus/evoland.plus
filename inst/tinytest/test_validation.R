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

# an unnamed ensemble is named by its position, also next to named ones
expect_equal(
  evoland.plus:::ensemble_members(list(a = 1:2, 3L, 4L))[["ensemble"]],
  c("a", "a", "2", "3")
)

# trans_similarity ####
# 1 -> 2 similarity on a 30 x 30 landscape that starts as class 1 everywhere and
# changes to class 2 in the given cells
similarity_of <- function(observed, simulated, ...) {
  changed <- function(cells) make_test_raster(30, 30, replace(rep(1, 900), cells, 2))
  evoland.plus:::trans_similarity(
    initial = changed(integer()),
    observed = changed(observed),
    simulated = changed(simulated),
    from_class = 1,
    to_class = 2,
    window_size = 5L,
    ...
  )
}
similarity_result <- function(n_observed, n_simulated, similarity, sim_to_obs = similarity) {
  list(
    n_observed = n_observed,
    n_simulated = n_simulated,
    similarity = similarity,
    similarity_observed_to_simulated = similarity,
    similarity_simulated_to_observed = sim_to_obs
  )
}

# a perfect match scores 1
expect_equal(similarity_of(1:60, 1:60), similarity_result(60, 60, 1))

# without any transition there is nothing to score
expect_equal(similarity_of(integer(), integer()), similarity_result(0, 0, NA_real_))

# only changed cells are averaged, so the unchanged background does not inflate the
# score: change in the bottom rows scores 0 against observed change in the top rows
expect_equal(similarity_of(1:60, 841:900), similarity_result(60, 60, 0))

# a change displaced by one cell scores the decay at distance 1, in both directions
expect_equal(
  similarity_of(c(315, 615), c(316, 616), decay_divisor = 2),
  similarity_result(2, 2, exp(-1 / 2))
)

# observed change with no simulated change scores 0 rather than NA
expect_equal(
  similarity_of(c(315, 615), integer()),
  similarity_result(2, 0, 0, sim_to_obs = NA_real_)
)
