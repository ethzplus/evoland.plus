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
    id_trans = 1:2,
    id_lulc_anterior = 1L,
    id_lulc_posterior = 2:3
  ),
  # neither quota can be split evenly between expander and patcher
  quota = data.table::data.table(
    id_trans = 1:2,
    rate = c(0.21, 0.01),
    n_anterior = 100L,
    quota = c(21L, 1L)
  ),
  potentials = data.table::CJ(id_trans = 1:2, id_coord = 1:100)[,
    value := c(0.21, 0.01)[id_trans]
  ],
  alloc_params = data.table::data.table(
    id_trans = 1:2,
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
  data.table::fread(file.path(work_dir, "expander_changes.csv")),
  data.table::data.table(`From*` = 1L, `To*` = 2:3, Cells = c(10L, 0L))
)
expect_equal(
  data.table::fread(file.path(work_dir, "patcher_changes.csv")),
  data.table::data.table(`From*` = 1L, `To*` = 2:3, Cells = c(11L, 1L))
)
expect_equal(
  data.table::fread(file.path(work_dir, "patcher_table.csv")),
  data.table::data.table(
    `From*` = 1L,
    `To*` = 2:3,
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
  c("001_id_trans_1.tif", "002_id_trans_2.tif")
)

# transitions without parameters (2), or with a mean patch size of 0 (3), change single cells in
# new patches, as with CLUMPY
unobserved_ctx <- dinamica_ctx
unobserved_ctx$viable_trans <- data.table::data.table(
  id_trans = 2:3,
  id_lulc_anterior = 1L,
  id_lulc_posterior = 2:3
)
unobserved_ctx$quota <- data.table::data.table(id_trans = 2:3, quota = 10L)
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
  c("patcher_changes.csv", "patcher_table.csv") |>
    lapply(\(file) data.table::fread(file.path(work_dir, file))[, !c("From*", "To*")]) |>
    do.call(what = cbind),
  data.table::data.table(
    Cells = c(10L, 10L),
    Mean_Patch_Size = 1L,
    Patch_Size_Variance = 0L,
    Patch_Isometry = 1L
  )
)
unlink(work_dir, recursive = TRUE)

# a whole period: one row per anterior row, each quota met, and the temporary working directory
# is removed; the fallback copies the anterior land use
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
expect_equal(
  tabulate(dinamica_posterior$id_lulc, nbins = 3L),
  if (getOption("evoland.plus.dinamica_fallback")) c(100L, 0L, 0L) else c(78L, 21L, 1L)
)
expect_equal(list.files(tempdir(), pattern = "^dinamica_"), dirs_before)
