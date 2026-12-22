library(tinytest)

# Test derive_alloc_params_t with simple synthetic rasters
# Create simple test rasters
# 5x5 grid with a simple transition pattern
lulc_ant <- terra::rast(
  ncols = 10,
  nrows = 5,
  xmin = 0,
  xmax = 10,
  ymin = 0,
  ymax = 5,
  crs = "epsg:4326"
)
lulc_post <- terra::rast(
  ncols = 10,
  nrows = 5,
  xmin = 0,
  xmax = 10,
  ymin = 0,
  ymax = 5,
  crs = "epsg:4326"
)

# Anterior: class 1 in center, class 2 elsewhere
# fmt: skip
terra::values(lulc_ant) <- c(
  2, 2, 2, 2, 2, 1, 1, 1, 1, 1,
  2, 1, 1, 1, 2, 1, 1, 1, 1, 1,
  2, 1, 1, 1, 2, 1, 1, 1, 1, 1,
  2, 1, 1, 1, 2, 1, 1, 1, 1, 1,
  2, 2, 2, 2, 2, 1, 1, 1, 1, 1
)

# Posterior: class 1 expanded to edges (transition 1->2)
# fmt: skip
terra::values(lulc_post) <- c(
  2, 2, 2, 2, 2, 1, 1, 1, 1, 1,
  2, 2, 2, 2, 2, 1, 1, 1, 2, 1,
  2, 2, 1, 2, 2, 1, 1, 1, 2, 1,
  2, 2, 2, 2, 2, 1, 1, 1, 2, 1,
  2, 2, 2, 2, 2, 1, 1, 1, 1, 1
)

# Test transition from class 1 to class 2
params <- evoland.plus:::compute_alloc_params_single(
  lulc_ant = lulc_ant,
  lulc_post = lulc_post,
  id_lulc_ant = 1L,
  id_lulc_post = 2L
)

expect_equal(
  params[c(
    "mean_patch_size",
    "patch_size_variance",
    "patch_elongation",
    "frac_expander"
  )],
  list(
    mean_patch_size = 3,
    patch_size_variance = NA_real_,
    patch_elongation = 1,
    frac_expander = 0.72727272
  ),
  tolerance = 1e-06
)

# A transition that was not observed has no parameters, so that the period does not enter the
# average over the periods
params_empty <- evoland.plus:::compute_alloc_params_single(
  lulc_ant = lulc_ant,
  lulc_post = lulc_ant, # Same raster, no transitions
  id_lulc_ant = 1L,
  id_lulc_post = 2L
)

expect_true(all(is.na(params_empty)))

# Patches are sets of cells connected by their edges (rook adjacency), as the CLUMPY patch
# grower builds them: two new cells in a row and a third touching them by a corner only are a
# patch of 2 and a patch of 1, not one patch of 3
lulc_post_corner <- lulc_ant
# fmt: skip
terra::values(lulc_post_corner) <- c(
  2, 2, 2, 2, 2, 1, 1, 1, 1, 1,
  2, 1, 1, 1, 2, 1, 1, 2, 2, 1,
  2, 1, 1, 1, 2, 1, 1, 1, 1, 2,
  2, 1, 1, 1, 2, 1, 1, 1, 1, 1,
  2, 2, 2, 2, 2, 1, 1, 1, 1, 1
)
expect_equal(
  evoland.plus:::compute_alloc_params_single(
    lulc_ant = lulc_ant,
    lulc_post = lulc_post_corner,
    id_lulc_ant = 1L,
    id_lulc_post = 2L
  )[c("mean_patch_size", "patch_size_variance", "frac_expander")],
  list(mean_patch_size = 1.5, patch_size_variance = 0.5, frac_expander = 0)
)

# A new patch counts whole, including the cells whose neighbors all changed too
lulc_post_block <- lulc_ant
lulc_post_block[2:4, 8:10] <- 2
expect_equal(
  evoland.plus:::compute_alloc_params_single(
    lulc_ant = lulc_ant,
    lulc_post = lulc_post_block,
    id_lulc_ant = 1L,
    id_lulc_post = 2L
  ),
  list(
    mean_patch_size = 9,
    patch_size_variance = NA_real_,
    patch_elongation = 0,
    frac_expander = 0
  )
)

# Square cells with floating point noise in the resolution, as when a raster is rebuilt from
# coords_t on a grid with a non-integer origin, are accepted
lulc_ant_noisy <- lulc_ant
terra::ext(lulc_ant_noisy) <- terra::ext(lulc_ant) + c(0, 1e-12, 0, 0)
expect_false(terra::res(lulc_ant_noisy)[1] == terra::res(lulc_ant_noisy)[2])
expect_silent(evoland.plus:::compute_alloc_params_single(
  lulc_ant = lulc_ant_noisy,
  lulc_post = lulc_ant_noisy,
  id_lulc_ant = 1L,
  id_lulc_post = 2L
))
