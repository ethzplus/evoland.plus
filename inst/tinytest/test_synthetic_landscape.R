library(tinytest)

set.seed(1)
landscape <- synthetic_landscape(n_periods = 3L, n_cells = 20L)
lulc <- terra::values(landscape$lulc)
drivers <- terra::values(landscape$drivers)

expect_equal(dim(lulc), c(400L, 3L))
expect_equal(names(landscape$lulc), paste0("id_period=", 1:3))
expect_equal(names(landscape$drivers), c("accessibility", "site_quality", "random_nuisance"))
expect_true(all(lulc %in% 1:4))
expect_true(all(drivers >= 0 & drivers <= 1))

# the lake never changes, and the changes are the four transitions of the process
expect_equal(lulc[, 1] == 4, lulc[, 3] == 4)
changes <- unique(paste(lulc[, 1:2], lulc[, 2:3])[lulc[, 1:2] != lulc[, 2:3]])
expect_equal(sort(changes), c("1 2", "1 3", "2 1", "2 3"))

# forest and arable cells can each make two transitions in every period after the first
truth <- landscape$probabilities
expect_equal(
  truth[, .N, keyby = id_period],
  data.table::data.table(id_period = 2:3, N = 2L * colSums(lulc[, 1:2] <= 2), key = "id_period")
)
expect_equal(truth[["id_lulc_anterior"]], lulc[cbind(truth[["cell"]], truth[["id_period"]] - 1)])
expect_true(truth[, all(probability > 0)])
expect_true(truth[, .(total = sum(probability)), by = .(id_period, cell)][, all(total <= 1)])
expect_equal(nrow(synthetic_landscape(n_periods = 1L, n_cells = 20L)$probabilities), 0L)

# the changes drawn follow the probabilities
map <- landscape$lulc[[1]]
probabilities <- evoland.plus:::synthetic_probabilities(map, landscape$drivers)
n_draws <- 200L
simulated <- replicate(
  n_draws,
  terra::values(evoland.plus:::synthetic_step(map, probabilities), mat = FALSE)
)
z <- probabilities[,
  .(
    z = (sum(simulated[cell, ] == id_lulc_posterior) / n_draws - sum(probability)) /
      sqrt(sum(probability * (1 - probability)) / n_draws)
  ),
  by = .(id_lulc_anterior, id_lulc_posterior)
]
expect_equal(nrow(z), 4L)
expect_true(all(abs(z[["z"]]) < 4))

# replays from a seed
set.seed(1)
expect_equal(terra::values(synthetic_landscape(n_periods = 3L, n_cells = 20L)$lulc), lulc)
