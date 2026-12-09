# neighbor_counts_cpp(), which counts the neighbor predictors, against a count in plain R
library(tinytest)

# an irregular set: integer coordinates, so that many distances fall exactly on the bounds
# (3-4-5 and 5-12-13 triangles) and many points coincide, plus a dense jittered cluster and a
# point of no class
set.seed(1)
n <- 400L
points <- data.frame(
  lon = c(sample(0:40, 300L, replace = TRUE), 20 + stats::rnorm(100L)),
  lat = c(sample(0:40, 300L, replace = TRUE), 20 + stats::rnorm(100L)),
  id_lulc = c(sample(1:3, n - 1L, replace = TRUE), NA)
)
relations <- data.frame(
  id_lulc = c(1L, 1L, 2L, 2L, 3L, 3L),
  distance_min = c(0, 5, 0, 2.5, 5, 0),
  distance_max = c(5, 10, 10, 7, 13, 13)
)
origins <- points[sample(n, 150L), c("lon", "lat")]

d <- sqrt(outer(origins$lon, points$lon, "-")^2 + outer(origins$lat, points$lat, "-")^2)
expected <- lapply(seq_len(nrow(relations)), \(r) {
  with(relations[r, ], {
    is_class <- matrix(points$id_lulc %in% id_lulc, nrow(d), n, byrow = TRUE)
    as.integer(rowSums(d > distance_min & d <= distance_max & is_class))
  })
})
expect_identical(evoland.plus:::neighbor_counts_cpp(points, origins, relations), expected)
