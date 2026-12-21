library(tinytest)

testextent <- terra::ext(c(
  xmin = 2697000,
  xmax = 2698000,
  ymin = 1252000,
  ymax = 1253000
))

# Create a set of coordinate points for testing
coords_t <- as_coords_t(terra::rast(testextent, resolution = 100, crs = "EPSG:2056"))

# terra::extract() at a coords_t, from a SpatRaster ####
# Create synthetic SpatRaster with multiple layers, extending beyond coords_t
rast_template <- terra::rast(
  extent = terra::extend(testextent, 10000),
  resolution = 100,
  crs = "EPSG:2056"
)

# Create multiple layers with different values
layer1 <- rast_template
terra::values(layer1) <- seq_len(terra::ncell(layer1))
names(layer1) <- "temperature"

layer2 <- rast_template
terra::values(layer2) <- seq_len(terra::ncell(layer2)) * 10
names(layer2) <- "precipitation"

layer3 <- rast_template
terra::values(layer3) <- seq_len(terra::ncell(layer3)) * 0.5
names(layer3) <- "elevation_diff"


# both layers are double, no warning; throw away result
expect_silent(terra::extract(c(layer2, layer3), coords_t))

# layer1 is int, will be coerced to double; keep result for inspection
expect_warning(
  raster_result <- terra::extract(
    rast_combined <- c(layer1, layer2, layer3),
    coords_t
  ),
  "By order of hierarchy, the molten data value column will be of type 'double'"
)

expect_identical(
  raster_result[id_coord %in% 1:2],
  data.table::data.table(
    id_coord = rep.int(1:2, 3L),
    layer = factor(
      rep(names(rast_combined), each = 2L),
      levels = names(rast_combined)
    ),
    value = c(21101.0, 21102.0, 211010.0, 211020.0, 10550.5, 10551.0)
  )
)
expect_equal(nrow(raster_result), 300L) # 100 coords * 3 layers

# Irregular coordinate points: sparse ones far apart, two 1 m apart in one cell, two 1 m apart
# on either side of a cell edge (at x = 2697500), and one outside the raster. Each point reads
# the cell it falls in, as terra's own point extraction does, and the outside point reads NA
irregular_coords <- as_coords_t(data.table::data.table(
  id_coord = 1:7,
  lon = c(2690123.4, 2705987.6, 2697450.2, 2697451.2, 2697499.5, 2697500.5, 2720000),
  lat = c(1245321.7, 1259876.5, 1252550.3, 1252550.8, 1252250, 1252250, 1252500)
))
data.table::setattr(irregular_coords, "epsg", 2056L)
irregular_result <- terra::extract(layer2, irregular_coords, na_omit = FALSE)
expect_equal(
  irregular_result$value,
  terra::extract(layer2, as.matrix(irregular_coords[, .(lon, lat)]))[[1L]]
)
# the close pair in one cell shares its value; the pair across the edge does not
expect_equal(irregular_result$value[3], irregular_result$value[4])
expect_true(irregular_result$value[5] != irregular_result$value[6])
expect_true(is.na(irregular_result$value[7]))
expect_equal(terra::extract(layer2, irregular_coords)$id_coord, 1:6)

# a raster in another CRS is read at the coordinate points projected to that CRS
layer2_wgs84 <- terra::project(layer2, "EPSG:4326")
expect_equal(
  terra::extract(layer2_wgs84, coords_t, na_omit = FALSE)$value,
  terra::vect(as.matrix(coords_t[, .(lon, lat)]), crs = "EPSG:2056") |>
    terra::project("EPSG:4326") |>
    terra::extract(x = layer2_wgs84, y = _) |>
    _[[2L]]
)

# terra::extract() at a coords_t, from a SpatVector ####
vect_data <-
  coords_t[, .(
    alternate_id_name = id_coord,
    population = .I * 1000L,
    lon,
    lat
  )] |>
  data.table::as.data.table() |>
  terra::vect(crs = "EPSG:2056") |>
  # this will create overlapping buffers, making extraction non-trivial
  terra::buffer(200)

expect_silent(vector_result <- terra::extract(vect_data, coords_t))

expect_equal(
  vector_result[id_coord == 1][order(attribute, -rank(value))],
  # fmt: skip
  data.table::data.table(
    id_coord = 1L,
    attribute = factor(
      rep(c("alternate_id_name", "population"), each = 6L),
      levels = c("alternate_id_name", "population")
    ),
    value = c(
      21,    12,    11,    3,    2,    1,
      21000, 12000, 11000, 3000, 2000, 1000
    )
  )
)

# Test na_omit parameter with SpatRaster containing NAs ####
rast_with_na <- rast_template
values_with_na <- seq_len(terra::ncell(rast_with_na))
# introduce NA for 30% of cells
set.seed(124555)
values_with_na[sample(seq_along(values_with_na), 210^2 * 0.3)] <- NA_integer_
terra::values(rast_with_na) <- values_with_na
names(rast_with_na) <- "with_na"

# Test with na_omit = TRUE (default)
result_na_omit_true <- terra::extract(rast_with_na, coords_t, na_omit = TRUE)
expect_true(all(!is.na(result_na_omit_true$value)))
# can test for equality given that we set the seed
expect_equal(nrow(result_na_omit_true), 67)

# Test with na_omit = FALSE
result_na_omit_false <- terra::extract(rast_with_na, coords_t, na_omit = FALSE)
expect_true(anyNA(result_na_omit_false$value))
expect_equal(nrow(result_na_omit_false), 100L)

# Test na_omit parameter with SpatVector containing NAs
vect_with_na <- vect_data
vect_with_na$population[1:20] <- NA_integer_

# Test with na_omit = TRUE (default)
vector_na_omit_true <- terra::extract(vect_with_na, coords_t, na_omit = TRUE)
expect_equal(nrow(vector_na_omit_true), 2016L)
expect_true(!anyNA(vector_na_omit_true$value))

# Test with na_omit = FALSE
vector_na_omit_false <- terra::extract(vect_with_na, coords_t, na_omit = FALSE)
expect_true(anyNA(vector_na_omit_false$value))


# our methods win over terra's for data.frames, also after subsetting rows; selecting columns
# keeps the class but drops the epsg attribute. A data.frame of coordinates goes to terra's
# method, which reads it as x and y
expect_equal(terra::extract(layer2, coords_t[id_coord <= 2L])[["id_coord"]], 1:2)
expect_error(terra::extract(layer2, coords_t[, .(id_coord, lon, lat)]), "epsg attribute")
expect_equal(
  names(terra::extract(layer2, data.frame(lon = coords_t[["lon"]], lat = coords_t[["lat"]]))),
  c("ID", "precipitation")
)

# terra::rast() from a table ####
# terra::rast() lays land use out on the grid of the coordinates, one layer per run and period
# in that order; points without a value are NA
lulc <- as_lulc_data_t(rbind(
  coords_t[, .(id_run = 0L, id_coord, id_lulc = 1L, id_period = 2L)],
  coords_t[id_coord <= 10L, .(id_run = 0L, id_coord, id_lulc = 2L, id_period = 10L)]
))
lulc_rast <- terra::rast(lulc, coords = coords_t)
expect_equal(names(lulc_rast), c("id_run_0_id_period_2", "id_run_0_id_period_10"))
expect_equal(as.vector(terra::ext(lulc_rast)), as.vector(testextent))
expect_equal(terra::res(lulc_rast), c(100, 100))
expect_equal(sum(!is.na(terra::values(lulc_rast[["id_run_0_id_period_10"]]))), 10L)
expect_equal(
  terra::extract(lulc_rast, coords_t)[, .N, by = .(layer, value)][["N"]],
  c(100L, 10L)
)
expect_equal(class(terra::rast(lulc[id_period == 2L], coords = coords_t))[1], "SpatRaster")
# land use metadata sets the classes as categories, labelled with pretty_name, keeping the
# layer names
lulc_meta <- as_lulc_meta_t(list(forest = list(pretty_name = "Forest"), urban = list()))
lulc_rast <- terra::rast(lulc, coords = coords_t, meta = lulc_meta)
expect_equal(
  list(names(lulc_rast), terra::cats(lulc_rast)),
  list(
    c("id_run_0_id_period_2", "id_run_0_id_period_10"),
    rep(list(data.frame(id_lulc = 1:2, label = c("Forest", "urban"))), 2L)
  )
)

# predictor data and transition potentials get one layer per predictor or transition, named
# after them through their metadata
preds <- as_pred_data_t(
  data.table::CJ(id_run = 0L, id_period = 0L, id_pred = 2:1, id_coord = 1:3)[,
    value := id_pred * 10 + id_coord
  ]
)
pred_rast <- terra::rast(preds, coords = coords_t)
expect_equal(
  names(pred_rast),
  c("id_run_0_id_period_0_id_pred_1", "id_run_0_id_period_0_id_pred_2")
)
expect_equal(
  terra::extract(pred_rast, coords_t[id_coord <= 3L])[["value"]],
  c(11, 12, 13, 21, 22, 23)
)
pred_meta <- as_pred_meta_t(list(
  slope = list(data_type = "float", pretty_name = "Slope"),
  elevation = list(data_type = "float")
))
expect_equal(
  names(terra::rast(preds, coords = coords_t, meta = pred_meta, label_col = "name")),
  c("id_run_0_id_period_0_pred_elevation", "id_run_0_id_period_0_pred_slope")
)
pots <- as_trans_pot_t(
  list(id_run = 0L, id_trans = 1L, id_period_post = 4L, id_coord = 1L, value = 0.5)
)
expect_equal(names(terra::rast(pots, coords = coords_t)), "id_run_0_id_trans_1_id_period_post_4")
trans_meta <- as_trans_meta_t(list(
  id_trans = 1L,
  id_lulc_anterior = 1L,
  id_lulc_posterior = 2L,
  cardinality = 1L,
  frequency_rel = 1,
  frequency_abs = 1
))
expect_equal(
  names(terra::rast(pots, coords = coords_t, meta = trans_meta)),
  "id_run_0_id_lulc_anterior_1_id_lulc_posterior_2_id_period_post_4"
)

# any table with id_coord: one layer per combination of layer_cols, or a single layer named
# after its one value column
shares <- as_ducklake_db_t(data.table::CJ(id_coord = 1:2, class = c("b", "a"))[, share := 0.5])
expect_equal(
  names(terra::rast(shares, coords = coords_t, layer_cols = "class")),
  c("class_a", "class_b")
)
expect_equal(
  names(terra::rast(shares[class == "a", .(id_coord, share)], coords = coords_t)),
  "share"
)
expect_error(terra::rast(shares, coords = coords_t), "value_col must name one column")
expect_error(
  terra::rast(shares, coords = coords_t, value_col = "share", layer_cols = character()),
  "one row per id_coord and layer"
)

# Test coords_grid and friends ####
# a 3 x 3 grid; terra numbers cells from the top left, so id_coord 1 (bottom left) is cell 7
grid_coords <- data.table::CJ(lat = c(5, 15, 25), lon = c(5, 15, 25))[,
  .(id_coord = .I, lon, lat)
]
data.table::setattr(grid_coords, "epsg", 2056L)
data.table::setattr(grid_coords, "resolution", 10)
grid <- evoland.plus:::coords_grid(grid_coords)
expect_equal(grid$cells$cell, c(7, 8, 9, 4, 5, 6, 1, 2, 3))

# values per coordinate point fill their cells; the others are NA, and the type is kept
some_values <- data.table::data.table(id_coord = c(2L, 5L, 9L), v = c(10L, 20L, 30L))
expect_identical(
  evoland.plus:::grid_values(grid, some_values, "v"),
  c(NA, NA, 30L, NA, 20L, NA, NA, 10L, NA)
)
some_rast <- evoland.plus:::grid_to_rast(grid, some_values, "v")
expect_equal(names(some_rast), "v")
# and read back per coordinate point
expect_equal(
  evoland.plus:::rast_to_grid(grid, some_rast)[!is.na(value)],
  data.table::data.table(id_coord = c(2L, 5L, 9L), value = c(10, 20, 30))
)
