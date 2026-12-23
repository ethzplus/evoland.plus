library(tinytest)

if (!at_home()) {
  exit_file("Dinamica tests skipped (not at_home)")
}

# alloc_dinamica_spec() on a hand-built allocation context, without a database. Where
# Dinamica is not installed, the test fallback copies the anterior land use, which still
# exercises writing the inputs and reading the posterior back; tinytest resets the option after this
# file
options(evoland.plus.dinamica_fallback = !nzchar(Sys.which("DinamicaConsole")))

grid_coords <- data.table::CJ(lat = seq(5, 95, 10), lon = seq(5, 95, 10))[,
  .(id_coord = .I, lon, lat)
]
data.table::setattr(grid_coords, "epsg", 2056L)
data.table::setattr(grid_coords, "resolution", 10)
dinamica_ctx <- list(
  id_run = 1L,
  id_period_post = 2L,
  anterior = grid_coords[, .(id_coord, id_lulc = 1L)],
  viable_trans = data.table::data.table(
    id_trans = 1L,
    id_lulc_anterior = 1L,
    id_lulc_posterior = 2L
  ),
  quota = data.table::data.table(id_trans = 1L, rate = 0.2, n_anterior = 100L, quota = 20L),
  potentials = grid_coords[, .(id_trans = 1L, id_coord, value = 0.2)],
  alloc_params = data.table::data.table(
    id_trans = 1L,
    mean_patch_size = 2,
    patch_size_variance = 1,
    patch_elongation = 0.328,
    frac_expander = 0.5
  ),
  grid = evoland.plus:::coords_grid(grid_coords)
)

# the inputs: tables in transition order, the anterior land use and one probability map
# per transition, all on the grid
work_dir <- tempfile("dinamica_inputs_")
dir.create(work_dir)
evoland.plus:::write_dinamica_inputs(dinamica_ctx, work_dir)
expect_equal(
  data.table::fread(file.path(work_dir, "trans_rates.csv")),
  data.table::data.table(`From*` = 1L, `To*` = 2L, Rate = 0.2)
)
expect_equal(
  data.table::fread(file.path(work_dir, "patcher_table.csv")),
  data.table::data.table(
    `From*` = 1L,
    `To*` = 2L,
    Mean_Patch_Size = 2L,
    Patch_Size_Variance = 1L,
    # the isometry at this elongation on the curve in Mazy (2022), fig. 3.10
    Patch_Isometry = 0.75
  )
)
expect_equal(
  evoland.plus:::rast_to_grid(dinamica_ctx$grid, terra::rast(file.path(work_dir, "anterior.tif"))),
  grid_coords[, .(id_coord, value = 1)]
)
expect_equal(
  list.files(file.path(work_dir, "probability_map_dir")),
  "001_id_trans_1.tif"
)

# transitions without parameters (2), or with a mean patch size of 0 (3), change single cells in
# new patches, as with CLUMPY
unobserved_ctx <- dinamica_ctx
unobserved_ctx$viable_trans <- data.table::data.table(
  id_trans = 2:3,
  id_lulc_anterior = 1L,
  id_lulc_posterior = 2:3
)
unobserved_ctx$quota <- data.table::data.table(id_trans = 2:3, rate = 0.1)
unobserved_ctx$potentials <- data.table::CJ(id_trans = 2:3, id_coord = 1:100)[, value := 0.1]
unobserved_ctx$alloc_params <- data.table::data.table(
  id_trans = 3L,
  mean_patch_size = 0,
  patch_size_variance = 0,
  patch_elongation = NA_real_,
  frac_expander = 0
)
evoland.plus:::write_dinamica_inputs(unobserved_ctx, work_dir)
expect_equal(
  c("expansion_table.csv", "patcher_table.csv") |>
    lapply(\(file) data.table::fread(file.path(work_dir, file))[, !c("From*", "To*")]) |>
    do.call(what = cbind),
  data.table::data.table(
    Frac_expander = c(1e-6, 1e-6),
    Mean_Patch_Size = 1L,
    Patch_Size_Variance = 0L,
    Patch_Isometry = 1L
  )
)
unlink(work_dir, recursive = TRUE)

# a whole period: one row per anterior row, only classes 1 and 2, and the temporary working
# directory is removed
dirs_before <- list.files(tempdir(), pattern = "^dinamica_")
if (getOption("evoland.plus.dinamica_fallback")) {
  expect_warning(
    dinamica_posterior <- alloc_dinamica_spec()$one_period(dinamica_ctx),
    "as fallback so we can test"
  )
} else {
  dinamica_posterior <- alloc_dinamica_spec()$one_period(dinamica_ctx)
}
expect_equal(dinamica_posterior$id_coord, 1:100)
expect_true(all(dinamica_posterior$id_lulc %in% 1:2))
# Dinamica changes the rate's share of the anterior class, 0.2 * 100 cells, but only because
# frac_expander splits them evenly: most splits lose a cell, see ?alloc_dinamica_spec. The
# fallback copies the anterior land use
expect_equal(
  sum(dinamica_posterior$id_lulc == 2L),
  if (getOption("evoland.plus.dinamica_fallback")) 0L else 20L
)
expect_equal(list.files(tempdir(), pattern = "^dinamica_"), dirs_before)
