# neighbor_counts_cpp(), which counts the neighbor predictors, against a count in plain R
library(tinytest)

# an irregular set: integer coordinates, so that many distances fall exactly on the bounds
# (3-4-5 and 5-12-13 triangles) and many points coincide, plus a dense jittered cluster and a
# point of no class
set.seed(1)
n <- 400L
map <- data.frame(
  id_coord = sample(1e5L, n),
  lon = c(sample(0:40, 300L, replace = TRUE), 20 + stats::rnorm(100L)),
  lat = c(sample(0:40, 300L, replace = TRUE), 20 + stats::rnorm(100L)),
  id_lulc = c(sample(1:3, n - 1L, replace = TRUE), NA)
)
relations <- data.frame(
  id_lulc = c(1L, 1L, 2L, 2L, 3L, 3L),
  distance_min = c(0, 5, 0, 2.5, 5, 0),
  distance_max = c(5, 10, 10, 7, 13, 13),
  is_max_included = c(FALSE, TRUE, FALSE, FALSE, TRUE, TRUE)
)
origins <- map$id_coord[sample(n, 150L)]
rows <- sample(200L, 150L)

expected <- local({
  i <- match(origins, map$id_coord)
  d <- sqrt(outer(map$lon[i], map$lon, "-")^2 + outer(map$lat[i], map$lat, "-")^2)
  is_other <- outer(i, seq_len(n), "!=")
  vapply(
    seq_len(nrow(relations)),
    \(r) {
      with(relations[r, ], {
        in_interval <- d >= distance_min &
          (d < distance_max | (is_max_included & d == distance_max))
        is_class <- matrix(map$id_lulc %in% id_lulc, nrow(d), n, byrow = TRUE)
        as.integer(rowSums(in_interval & is_class & is_other))
      })
    },
    integer(length(origins))
  )
})

for (threads in c(1L, 3L)) {
  out <- lapply(seq_len(nrow(relations)), \(r) rep(NA_integer_, 200L))
  evoland.plus:::neighbor_counts_cpp(map, origins, rows, relations, out, n_threads = threads)
  expect_identical(do.call(cbind, out)[rows, ], expected, info = paste(threads, "threads"))
  expect_true(all(is.na(do.call(cbind, out)[-rows, ])))
}

expect_error(
  evoland.plus:::neighbor_counts_cpp(map, -1L, 1L, relations, out),
  "not on the map"
)
