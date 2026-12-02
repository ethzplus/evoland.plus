library(tinytest)

# The CLUMPY allocation backend (src/alloc_clumpy.cpp) against Mazy (2022),
# https://theses.hal.science/tel-04382012v1, Ch. 3. Everything here is deterministic or
# reproduces the random draws in R: the C++ code draws from R's generator, so after the same
# set.seed() the test knows every uniform the allocator sees. Properties that only hold on
# average are in test_alloc_clumpy_stat.R.

# must_cpp: Multinomial Sampling Test ####
# Mazy App. 3.B.1, eq. 3.B.1: one uniform u per cell picks the first state w whose cumulative
# probability exceeds u; the last column is the stay state, taken when no other is.
row_cumsum <- function(x) {
  for (j in seq_len(ncol(x))[-1L]) {
    x[, j] <- x[, j] + x[, j - 1L]
  }
  x
}
must_oracle <- function(prob, states, u) {
  states[pmin(rowSums(u >= row_cumsum(prob)) + 1L, ncol(prob))]
}
set.seed(1L)
must_prob <- matrix(stats::runif(600L), ncol = 3L) / 3 # rows sum below 1
must_states <- c(10L, 20L, 30L)
set.seed(2L)
must_drawn <- evoland.plus:::must_cpp(must_prob, must_states)
set.seed(2L)
must_u <- stats::runif(200L)
expect_equal(must_drawn, must_oracle(must_prob, must_states, must_u))
# all three states occur, so the comparison exercises every branch
expect_equal(sort(unique(must_drawn)), must_states)
# a row summing above 1 is rescaled to sum to 1 for its draw, and one warning says how many
# rows were: here the rows tripled, of which those summing above 1
must_tripled <- must_prob * 3
set.seed(2L)
expect_warning(
  must_rescaled <- evoland.plus:::must_cpp(must_tripled, must_states),
  paste0(sum(rowSums(must_tripled) > 1), " cell draws summed above 1")
)
expect_equal(
  must_rescaled,
  must_oracle(must_tripled / pmax(rowSums(must_tripled), 1), must_states, must_u)
)

# area samplers ####
# both are parameterised by the mean E and variance V of the patch area in cells, rounded to
# whole cells and at least 1; the draws below are reproduced with R's own samplers
set.seed(1L)
lognorm_drawn <- vapply(1:50, \(i) evoland.plus:::sample_lognorm_area_cpp(4, 2), integer(1))
set.seed(1L)
expect_equal(
  lognorm_drawn,
  # a log-normal with mean E and variance V has sdlog^2 = log(1 + V / E^2) and
  # meanlog = log(E) - sdlog^2 / 2
  stats::rlnorm(50L, meanlog = log(4) - log(1 + 2 / 16) / 2, sdlog = sqrt(log(1 + 2 / 16))) |>
    round() |>
    pmax(1)
)
set.seed(1L)
normal_drawn <- vapply(1:50, \(i) evoland.plus:::sample_normal_area_cpp(4, 2), integer(1))
set.seed(1L)
expect_equal(normal_drawn, pmax(round(pmax(stats::rnorm(50L, 4, sqrt(2)), 1)), 1))
# without variance the area is the mean
expect_equal(evoland.plus:::sample_lognorm_area_cpp(5, 0), 5L)
expect_equal(evoland.plus:::sample_lognorm_area_cpp(1, 0), 1L)
expect_equal(evoland.plus:::sample_normal_area_cpp(5, 0), 5L)

# patch elongation ####
# Mazy eq. 3.I.12: e = 1 - sqrt(lambda_min / lambda_max) of the second central moments of the
# cell coordinates. Measured through calculate_class_stats_cpp(), which shares the definition
# (src/clumpy_geometry.h) with the patch grower.
patch_stats <- function(cells, nrow = 4L, ncol = 4L, directions = 8L) {
  patch <- matrix(NA_integer_, nrow, ncol)
  patch[cells] <- 1L
  evoland.plus:::calculate_class_stats_cpp(patch, cellsize = 1, directions = directions)
}
elongation <- function(...) patch_stats(...)[["patch_elongation_mean"]]
expect_equal(elongation(cbind(1, 1)), 0) # a single cell is isometric by convention
expect_equal(elongation(cbind(1, 1:2)), 1) # domino: all variance along one axis
expect_equal(elongation(cbind(1, 1:4)), 1)
expect_equal(elongation(cbind(c(1, 1, 2, 2), c(1, 2, 1, 2))), 0) # 2 x 2 square
# L-tromino (1,1), (1,2), (2,1): the moment matrix [[2, -1], [-1, 2]] / 9 has eigenvalues 1/9
# and 3/9
expect_equal(elongation(cbind(c(1, 1, 2), c(1, 2, 1))), 1 - 1 / sqrt(3))
# the eigenvalues do not depend on position or on which axis is which
expect_equal(elongation(cbind(c(3, 3, 4), c(2, 3, 2))), 1 - 1 / sqrt(3))
expect_equal(elongation(cbind(c(1, 2, 1), c(1, 1, 2))), 1 - 1 / sqrt(3))
# two cells touching by a corner are one patch by queen adjacency, two by rook adjacency
expect_equal(patch_stats(cbind(1:2, 1:2))[["patch_count"]], 1L)
expect_equal(patch_stats(cbind(1:2, 1:2), directions = 4L)[["patch_count"]], 2L)
expect_error(patch_stats(cbind(1, 1), directions = 6L), "directions must be 4 or 8")

# raster_neighbors_cpp ####

expect_equal(
  evoland.plus:::raster_neighbors_cpp(3L, 4L), # 3-row, 4-col raster (12 cells)
  list(
    above = c(0L, 0L, 0L, 0L, 1L, 2L, 3L, 4L, 5L, 6L, 7L, 8L),
    below = c(5L, 6L, 7L, 8L, 9L, 10L, 11L, 12L, 0L, 0L, 0L, 0L),
    left = c(0L, 1L, 2L, 3L, 0L, 5L, 6L, 7L, 0L, 9L, 10L, 11L),
    right = c(2L, 3L, 4L, 0L, 6L, 7L, 8L, 0L, 10L, 11L, 12L, 0L)
  )
)

# grow_patch_cpp ####

# 4x4 raster, all class 1, no obstacles
n <- 16L
landscape <- as.integer(rep(1L, n))
ant_land <- as.integer(rep(1L, n))
probs <- rep(0.8, n)
nbrs <- evoland.plus:::raster_neighbors_cpp(4L, 4L)

patch <- evoland.plus:::grow_patch_cpp(
  landscape = landscape, # changes landscape by reference
  ant_landscape = ant_land,
  probs = probs,
  nbr_above = nbrs$above,
  nbr_below = nbrs$below,
  nbr_left = nbrs$left,
  nbr_right = nbrs$right,
  pivot = 1L,
  target_area = 4L,
  from_class = 1L,
  to_class = 2L,
  elongation = 0.5,
  ncol = 4L
)
expect_equal(patch, c(1L, 2L, 5L, 3L))
expect_equal(
  landscape,
  c(2L, 2L, 2L, 1L, 2L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L)
)

# Pivot with wrong class -> empty result
landscape_wrong <- as.integer(rep(2L, n))
patch_empty <- evoland.plus:::grow_patch_cpp(
  landscape = landscape_wrong,
  ant_landscape = ant_land,
  probs = probs,
  nbr_above = nbrs$above,
  nbr_below = nbrs$below,
  nbr_left = nbrs$left,
  nbr_right = nbrs$right,
  pivot = 1L,
  target_area = 4L,
  from_class = 1L,
  to_class = 2L,
  elongation = 0.5,
  ncol = 4L
)
expect_length(patch_empty, 0L)

# avoid_aggregation: a patch that would touch another patch of its transition fails entirely.
# 1x4 row [1,1,2,1] (cell 3 is an existing class-2 patch, originally class 1).
nbr14 <- evoland.plus:::raster_neighbors_cpp(1L, 4L)
land_adj <- as.integer(c(1L, 1L, 2L, 1L))
ant_adj <- as.integer(c(1L, 1L, 1L, 1L))
probs_adj <- rep(1.0, 4L)

# With avoid_aggregation = TRUE, growing from cell 1 toward area 3 hits cell 3 (a foreign patch)
# and fails -> nothing allocated.
patch_agg <- evoland.plus:::grow_patch_cpp(
  landscape = land_adj,
  ant_landscape = ant_adj,
  probs = probs_adj,
  nbr_above = nbr14$above,
  nbr_below = nbr14$below,
  nbr_left = nbr14$left,
  nbr_right = nbr14$right,
  pivot = 1L,
  target_area = 3L,
  from_class = 1L,
  to_class = 2L,
  elongation = 0.0,
  ncol = 4L,
  avoid_aggregation = TRUE
)
expect_length(patch_agg, 0L)

# With avoid_aggregation = FALSE, it touches the other patch and grows as far as it can (cells
# 1 and 2), short of its area.
land_adj2 <- as.integer(c(1L, 1L, 2L, 1L))
patch_noagg <- evoland.plus:::grow_patch_cpp(
  landscape = land_adj2,
  ant_landscape = ant_adj,
  probs = probs_adj,
  nbr_above = nbr14$above,
  nbr_below = nbr14$below,
  nbr_left = nbr14$left,
  nbr_right = nbr14$right,
  pivot = 1L,
  target_area = 3L,
  from_class = 1L,
  to_class = 2L,
  elongation = 0.0,
  ncol = 4L,
  avoid_aggregation = FALSE
)
expect_equal(sort(patch_noagg), c(1L, 2L))
expect_equal(land_adj2, c(2L, 2L, 2L, 1L))

# With avoidance, so does a patch that runs out of cells of its class before its area: cell 3 is
# land of class 3 since before the period, which is no patch, but leaves cells 1 and 2 for a
# patch of 3.
land_short <- as.integer(c(1L, 1L, 3L, 1L))
patch_short <- evoland.plus:::grow_patch_cpp(
  landscape = land_short,
  ant_landscape = land_short,
  probs = probs_adj,
  nbr_above = nbr14$above,
  nbr_below = nbr14$below,
  nbr_left = nbr14$left,
  nbr_right = nbr14$right,
  pivot = 1L,
  target_area = 3L,
  from_class = 1L,
  to_class = 2L,
  elongation = 0.0,
  ncol = 4L,
  avoid_aggregation = TRUE
)
expect_length(patch_short, 0L)
expect_equal(land_short, c(1L, 1L, 3L, 1L))

# allocate_clumpy_cpp ####
# allocate_clumpy_cpp() with the transitions from[t] -> to[t] and the potentials values[[t]] on
# the 1-based cells cells[[t]], ascending; uSAM ignores the quota
clumpy_cpp <- function(
  landscape,
  nrow,
  ncol,
  from,
  to,
  cells,
  values,
  quota,
  area_mean = 1,
  area_var = 0,
  elongation = 0,
  method = "uPAM",
  area_dist = "normal", # with a variance of 0, every patch has exactly area_mean cells
  avoid_aggregation = TRUE,
  batch_size = 0L,
  n_bins = 100L
) {
  id_trans <- seq_along(from)
  evoland.plus:::allocate_clumpy_cpp(
    landscape = landscape,
    nrow = nrow,
    ncol = ncol,
    transitions = data.frame(
      id_trans = id_trans,
      id_lulc_anterior = from,
      id_lulc_posterior = to,
      quota = as.integer(quota),
      mean_patch_size = area_mean,
      patch_size_variance = area_var,
      patch_elongation = elongation
    ),
    potentials = data.frame(
      id_trans = rep(id_trans, lengths(cells)),
      cell = as.integer(unlist(cells)),
      value = as.numeric(unlist(values))
    ),
    method = method,
    area_dist = area_dist,
    avoid_aggregation = avoid_aggregation,
    batch_size = batch_size,
    n_bins = n_bins
  )
}
# one transition 1 -> 2 on a square of class 1 unless said otherwise; potentials are recycled
# over the cells and passed where positive, and the quota is round(rate * cells), as
# allocation_context() takes it
allocate_square <- function(
  n_side,
  potential,
  rate,
  area_mean = 1,
  area_var = 0,
  method = "uPAM",
  trans_to = 2L,
  batch_size = 0L,
  avoid_aggregation = TRUE,
  elongation = 0,
  area_dist = "normal",
  extra_trans_to = integer(0)
) {
  n_cells <- n_side^2
  n_extra <- length(extra_trans_to)
  values <- rep_len(potential, n_cells)
  clumpy_cpp(
    landscape = rep(1L, n_cells),
    nrow = n_side,
    ncol = n_side,
    from = rep(1L, 1L + n_extra),
    to = c(trans_to, extra_trans_to),
    cells = c(list(which(values > 0)), rep(list(integer(0)), n_extra)),
    values = c(list(values[values > 0]), rep(list(numeric(0)), n_extra)),
    quota = c(round(rate * n_cells), rep(0, n_extra)),
    area_mean = area_mean,
    area_var = area_var,
    elongation = elongation,
    method = method,
    area_dist = area_dist,
    avoid_aggregation = avoid_aggregation,
    batch_size = batch_size
  )
}
# the contract R keeps is checked once, on entry
expect_error(
  clumpy_cpp(rep(1L, 4L), 2L, 2L, 1L, 2L, list(1:2), list(c(0.1, 0)), quota = 1L),
  "value must be finite and above 0"
)
expect_error(allocate_square(5L, 0.1, 0.1, area_mean = 0), "mean_patch_size must be finite")
expect_error(allocate_square(5L, 0.1, 0.1, method = "uMAP"), "method must be")
expect_error(
  clumpy_cpp(rep(1L, 4L), 2L, 2L, 1L, 2L, list(c(2L, 1L)), list(c(0.1, 0.2)), quota = 1L),
  "potentials must be sorted by id_trans and cell"
)
n_changed <- function(seed, ...) {
  set.seed(seed)
  sum(allocate_square(...) == 2L)
}
# sizes of the rook-connected patches of class 2
rook_patches <- function(posterior, n_side) {
  ifelse(posterior == 2L, 1L, NA_integer_) |>
    matrix(nrow = n_side) |>
    evoland.plus:::calculate_class_stats_cpp(cellsize = 1, directions = 4L)
}

## uSAM ####
# Mazy sec. 3.4.1: every cell of an anterior class is tested once with MuST, anterior classes
# in ascending order, cells in raster order. The posterior map follows from the uniforms.
# `potential` is a cells x transitions matrix.
usam_oracle <- function(landscape, trans_from, trans_to, potential) {
  posterior <- landscape
  for (id_lulc in sort(unique(trans_from))) {
    pool <- which(landscape == id_lulc)
    trans <- which(trans_from == id_lulc)
    u <- stats::runif(length(pool))
    selected <- rowSums(u >= row_cumsum(potential[pool, trans, drop = FALSE])) + 1L
    changes <- selected <= length(trans)
    posterior[pool[changes]] <- trans_to[trans[selected[changes]]]
  }
  posterior
}
# three classes with a block without data; class 1 can become 2 or 3, class 3 can become 1,
# class 2 does not change
set.seed(7L)
usam_landscape <- sample(1:3, 400L, replace = TRUE)
usam_landscape[101:140] <- NA_integer_
usam_from <- c(1L, 1L, 3L)
usam_to <- c(2L, 3L, 1L)
usam_potential <- matrix(stats::runif(1200L, 0, 0.4), ncol = 3L)
for (trans in 1:3) {
  usam_potential[!usam_landscape %in% usam_from[trans], trans] <- 0
}
usam_cells <- lapply(1:3, \(trans) which(usam_potential[, trans] > 0))
set.seed(99L)
usam_posterior <- clumpy_cpp(
  landscape = usam_landscape,
  nrow = 20L,
  ncol = 20L,
  from = usam_from,
  to = usam_to,
  cells = usam_cells,
  values = lapply(1:3, \(trans) usam_potential[usam_cells[[trans]], trans]),
  quota = 0L,
  method = "uSAM",
  avoid_aggregation = FALSE,
  area_dist = "lognormal"
)
set.seed(99L)
expect_equal(usam_posterior, usam_oracle(usam_landscape, usam_from, usam_to, usam_potential))
# a cell changes at most once and only along a declared transition: class 2 and the cells
# without data are untouched (implied by the oracle, stated for the reader)
expect_equal(usam_posterior[usam_landscape %in% 2L], rep(2L, sum(usam_landscape %in% 2L)))
expect_true(all(is.na(usam_posterior[101:140])))

# a potential of 1 changes every cell, whatever is drawn; no potential changes none
expect_equal(n_changed(1L, 5L, potential = 1, rate = 1, method = "uSAM"), 25L)
# (where uPAM cannot meet a quota, it says so)
expect_warning(no_potential <- n_changed(1L, 5L, potential = 0, rate = 0.3), "not met by 8 cells")
expect_equal(no_potential, 0L)
# only cells that carry a potential can change
set.seed(9L)
expect_equal(
  which(allocate_square(5L, rep(c(1, 0, 0, 0, 0, 0), length.out = 25L), 1, method = "uSAM") == 2L),
  c(1L, 7L, 13L, 19L, 25L)
)

## uPAM: updating the probabilities ####
# Mazy & Longaretti (2023), App. D.1, E.2.2: an urn per bin, here a bin of potential, with N
# cells left and N_v of them still due to change; a cell's probability is its own potential
# times N_v over the potentials of the N cells. `potential` is a cells x transitions matrix,
# a vector for one transition; patches are of transition `trans`, columns of `potential`, and
# have `area_mean` cells on average. Removed cells were allocated to `allocated_to`, 0 for a
# failed patch; by default, the pivots to their transition and the other cells to none.
urn <- function(
  potential,
  quota,
  n_bins,
  pivot = integer(0),
  size = integer(0),
  removed = pivot,
  trans = rep(1L, length(pivot)),
  min_expected = 0,
  area_mean = 1,
  allocated_to = c(0L, trans)[match(removed, pivot, nomatch = 0L) + 1L]
) {
  evoland.plus:::urn_bins_cpp(
    as.matrix(potential),
    quota,
    n_bins,
    rep_len(min_expected, length(quota)),
    pivot,
    trans,
    size,
    removed,
    allocated_to,
    rep_len(area_mean, length(quota))
  )
}
# the bins, probabilities and expected counts of a single transition, and the expected count
# moved between its bins
urn1 <- function(...) {
  bins <- urn(...)
  list(
    bin = bins[["bin"]][, 1L],
    probability = bins[["probability"]][, 1L],
    expected = bins[["expected"]][[1L]],
    moved = bins[["moved"]]
  )
}
# 10 cells at 0.2 and 10 at 0.6, quota 8: two bins, as equal potentials are never split,
# expecting 2 and 6 cells
two_strata <- rep(c(0.2, 0.6), each = 10L)
expect_equal(
  urn1(two_strata, 8, n_bins = 10L),
  list(bin = rep(1:2, each = 10L), probability = two_strata, expected = c(2, 6), moved = 0)
)
# three cells of the second bin allocated, two of the first failed: 3 balls of state v among 7
# in the second, 2 among 8 in the first
after <- urn1(
  two_strata,
  8,
  n_bins = 10L,
  pivot = 11:13,
  size = rep(1L, 3L),
  removed = c(1:2, 11:13)
)
expect_equal(after[["expected"]], c(2, 3))
expect_equal(after[["probability"]], c(0, 0, rep(2 / 8, 8L), 0, 0, 0, rep(3 / 7, 7L)))
# a patch of 3 cells from a pivot in the second bin, spilling into the first, counts as 3 cells
# of the second bin; its other cells leave the first bin as failed cells do
spilled <- urn1(
  two_strata,
  8,
  n_bins = 10L,
  pivot = 11L,
  size = 3L,
  removed = c(1:2, 11L),
  allocated_to = c(1L, 1L, 1L)
)
expect_equal(spilled[["expected"]], c(2, 3))
expect_equal(spilled[["probability"]][c(3L, 12L)], c(0.2 * 2 / 1.6, 0.6 * 3 / 5.4))
# the expected counts are scaled to the quota, here half the sum of the potentials
expect_equal(urn1(two_strata, 4, n_bins = 10L)[["probability"]], two_strata / 2)
# within a bin, the update is shared in proportion to the potentials: one bin of 0.2 and 0.6,
# expecting 1.6 cells; once one cell is allocated, 0.6 cells are due from a mass of 1
shared <- urn1(c(0.2, 0.6, 0.2, 0.6), 1.6, n_bins = 1L, pivot = 2L, size = 1L)
expect_equal(shared[["probability"]], c(0.12, 0, 0.12, 0.36))
# bins of about equal potential mass: 0.01, ..., 0.10 in two bins, cut where the first holds
# half the mass (0.01 + ... + 0.07 = 0.28 >= 0.275); cells without potential have none
expect_equal(urn1(c(1:10 / 100, 0), 0.55, n_bins = 2L)[["bin"]], c(rep(1L, 7L), rep(2L, 3L), 0L))
# a bin must expect at least min_expected cells, which allows at most 5 bins of 0.1 here; the
# cuts at whole cells leave 4
expect_equal(
  urn1(c(1:10 / 100, 0), 0.55, n_bins = 10L, min_expected = 0.1)[["expected"]],
  c(0.15, 0.13, 0.17, 0.10)
)
# once a bin's expected count is used up, its cells are not drawn any more
expect_equal(
  urn1(two_strata, 8, n_bins = 10L, pivot = 1L, size = 2L)[["probability"]],
  c(0, rep(0, 9L), rep(0.6, 10L))
)
# A bin holds at most one patch per cell left. Seven cells of the second bin failed: its 3
# cells can hold 3 of the 6 cells it expects, and the other 3 go to the first bin, the only
# one that has room. With patches of 2 cells, the 3 cells can hold all 6.
expect_equal(
  urn1(two_strata, 8, n_bins = 10L, removed = 11:17)[c("expected", "moved")],
  list(expected = c(5, 3), moved = 3)
)
expect_equal(
  urn1(two_strata, 8, n_bins = 10L, removed = 11:17, area_mean = 2)[c("expected", "moved")],
  list(expected = c(2, 6), moved = 0)
)
# The excess goes to the bins with room in proportion to the potential mass of their cells that
# can still change, allocated or not, so that each of those cells gets the same probability per
# unit of potential. Ten cells each at 0.1, 0.3 and 0.6 expect 1, 3 and 6; two cells at 0.3
# were allocated and eight at 0.6 failed. The 4 cells the third bin cannot hold go 1 and 3 to
# the others, by the masses 1 and 3 of all their cells: both then expect twice their potentials
# in all (2 of 1, and 2 + 4 of 3), and the 8 cells left at 0.3 get 0.5 each. By the masses of
# the cells left in the pool, 1 and 2.4, the second bin would have got less than its due.
three_strata <- rep(c(0.1, 0.3, 0.6), each = 10L)
owed <- urn1(
  three_strata,
  10,
  n_bins = 10L,
  pivot = 11:12,
  size = c(1L, 1L),
  removed = c(11:12, 21:28)
)
expect_equal(owed[c("expected", "moved")], list(expected = c(2, 4, 2), moved = 4))
expect_equal(owed[["probability"]][c(1L, 13L)], c(0.2, 0.5))
# A bin that cannot hold its share passes the rest on. Five cells at 0.3 failed as well: the 4
# go 1.6 and 2.4 to the others, by masses 1 and 1.5; the second can hold 5 and passes 0.4 on
# to the first. The 4 cells count as moved once.
cascade <- urn1(three_strata, 10, n_bins = 10L, removed = c(11:15, 21:28))
expect_equal(cascade[c("expected", "moved")], list(expected = c(3, 5, 2), moved = 4))
expect_equal(
  cascade[["probability"]],
  c(rep(0.3, 10L), rep(c(0, 1), each = 5L), rep(c(0, 1), c(8L, 2L)))
)

# With several transitions from one class, the bins are joint (App. D.3.4): cells with the
# same potentials for all transitions are exchangeable for each of them. Transition A at 0.6 or
# 0.1 and B at 0.2 or 0.4, two cells of each pair: the class is cut on A, which varies most,
# then on B, into four bins. A, equal within either half, keeps one bin per half.
joint_potential <- cbind(
  A = rep(c(0.6, 0.1), each = 4L),
  B = rep(c(0.2, 0.2, 0.4, 0.4), 2L)
)
joint <- urn(joint_potential, quota = c(2.8, 2.4), n_bins = 4L)
expect_equal(joint[["leaf"]], c(3L, 3L, 4L, 4L, 1L, 1L, 2L, 2L))
expect_equal(
  joint[["bin"]],
  cbind(rep(2:1, each = 4L), c(3L, 3L, 4L, 4L, 1L, 1L, 2L, 2L)),
  check.attributes = FALSE
)
# a cell taken by A leaves B's bin of cells that share both its potentials: the probability B
# loses there goes to cell 2, at 0.6 for A as cell 1, and not to cells 5 and 6, which share
# only B's potential (bins per transition would give each of 2, 5, 6 a third of it)
taken <- urn(joint_potential, quota = c(2.8, 2.4), n_bins = 4L, pivot = 1L, size = 1L)
expect_equal(taken[["expected"]], list(c(0.4, 1.4), c(0.4, 0.8, 0.4, 0.8)))
expect_equal(
  taken[["probability"]],
  cbind(
    c(0, rep(0.6 * 1.4 / 1.8, 3L), rep(0.1, 4L)),
    c(0, 0.4, 0.4, 0.4, 0.2, 0.2, 0.4, 0.4)
  ),
  check.attributes = FALSE
)
# a transition that would expect fewer than min_expected cells on a side of a cut keeps the
# node as one bin: B expects 1.2 cells in either half, short of 1.3
coarse <- urn(joint_potential, quota = c(2.8, 2.4), n_bins = 4L, min_expected = c(0, 1.3))
expect_equal(coarse[["leaf"]], rep(2:1, each = 4L))
expect_equal(coarse[["bin"]][, 2L], rep(1L, 8L))

## uPAM: quantity of change ####
# Mazy sec. 3.4.2: patches are allocated until the quantity of change of the transition is
# used up, so the allocated cells reach the quota and exceed it by less than one patch.
# Checked over seeds, with patches of exactly 6 cells on 1600 cells: quota 80, i.e. 14 patches.
seeds <- 1:20
expect_equal(
  vapply(seeds, n_changed, numeric(1), n_side = 40L, potential = 0.05, rate = 0.05, area_mean = 6),
  rep(84, 20L)
)
# the same when patches may merge
expect_equal(
  vapply(
    seeds,
    n_changed,
    numeric(1),
    n_side = 40L,
    potential = 0.05,
    rate = 0.05,
    area_mean = 6,
    avoid_aggregation = FALSE
  ),
  rep(84, 20L)
)
# a quota of a single patch: with 400 cells at potential 0.01 and patches of 4 cells, a MuST
# pass selects no pivot with probability exp(-1); the pass is repeated until one is
expect_equal(
  vapply(seeds, n_changed, numeric(1), n_side = 20L, potential = 0.01, rate = 0.01, area_mean = 4),
  rep(4, 20L)
)
# mono-pixel patches meet a quota exactly: 0.026 * 400 = 10.4 gives 10 cells, 0.001 * 400 = 0.4
# gives none
expect_equal(
  vapply(seeds, n_changed, numeric(1), n_side = 20L, potential = 0.026, rate = 0.026),
  rep(10, 20L)
)
expect_equal(
  vapply(seeds, n_changed, numeric(1), n_side = 20L, potential = 0.001, rate = 0.001),
  rep(0, 20L)
)
# log-normal areas: the bound holds with the largest patch of the realisation
expect_true(all(vapply(
  seeds,
  function(seed) {
    set.seed(seed)
    posterior <-
      allocate_square(40L, 0.05, 0.05, area_mean = 6, area_var = 4, area_dist = "lognormal")
    largest <- max(table(terra::values(terra::patches(
      terra::rast(matrix(ifelse(posterior == 2L, 1, NA), 40L, byrow = TRUE)),
      directions = 4L
    ))))
    sum(posterior == 2L) >= 80L && sum(posterior == 2L) < 80L + largest
  },
  logical(1)
)))

## uPAM: patches ####
# Mazy sec. 3.2.4 and App. 3.D.1.2: patches of one period must not merge, or the patch sizes
# shift towards larger patches. With avoid_aggregation and patches of exactly 6 cells at a
# density where patches crowd (a tenth of the map), every rook-connected patch has 6 cells.
set.seed(3L)
crowded <- allocate_square(40L, 0.1, 0.1, area_mean = 6)
expect_equal(
  rook_patches(crowded, 40L)[c("patch_count", "patch_area_mean", "patch_area_variance")],
  data.frame(patch_count = 27L, patch_area_mean = 6, patch_area_variance = 0)
)
expect_equal(sum(crowded == 2L), 27L * 6L)
# without it patches merge: the same quota sits in fewer, larger patches, and as no patch fails,
# no expected change is moved
set.seed(3L)
expect_silent(merged <- allocate_square(40L, 0.1, 0.1, area_mean = 6, avoid_aggregation = FALSE))
expect_true(rook_patches(merged, 40L)[["patch_area_mean"]] > 6)
expect_equal(sum(merged == 2L), 162L)

# A 1 x 5 row with every cell demanded, in patches of 2 cells. Without avoidance the patches
# merge and tile the row. With it, patches never touch: every rook-connected patch has 2 cells,
# which leaves at least one cell unchanged, and one warning says that the quota is not met.
allocate_row <- function(seed, avoid_aggregation) {
  set.seed(seed)
  clumpy_cpp(
    landscape = rep(1L, 5L),
    nrow = 1L,
    ncol = 5L,
    from = 1L,
    to = 2L,
    cells = list(1:5),
    values = list(rep(1, 5L)),
    quota = 5L,
    area_mean = 2,
    batch_size = 1L,
    avoid_aggregation = avoid_aggregation
  )
}
for (seed in 1:5) {
  expect_equal(allocate_row(seed, avoid_aggregation = FALSE), rep(2L, 5L))
  expect_warning(
    row_avoiding <- allocate_row(seed, avoid_aggregation = TRUE),
    "uPAM: the quota was not met by [1-3] cells?,"
  )
  changed_runs <- rle(row_avoiding)
  expect_true(all(changed_runs[["lengths"]][changed_runs[["values"]] == 2L] == 2L))
}
# where every bin can hold its expected count, nothing is said
expect_silent(allocate_square(40L, 0.05, 0.05, area_mean = 6))

## relabeling ####
# the realisation depends on the classes only through which cells belong to which transition:
# another id for the posterior class, or a further transition without potential or demand,
# leaves the allocated cells the same under one seed
set.seed(5L)
reference <- allocate_square(30L, 0.05, 0.05, area_mean = 4, area_var = 2, area_dist = "lognormal")
set.seed(5L)
relabeled <-
  allocate_square(
    30L,
    0.05,
    0.05,
    area_mean = 4,
    area_var = 2,
    area_dist = "lognormal",
    trans_to = 7L
  )
expect_equal(which(relabeled == 7L), which(reference == 2L))
set.seed(5L)
expect_equal(
  allocate_square(
    30L,
    0.05,
    0.05,
    area_mean = 4,
    area_var = 2,
    area_dist = "lognormal",
    extra_trans_to = 3L
  ),
  reference
)

# alloc_clumpy_spec on a hand-built allocation context ####
# a 10 x 10 grid of class 1 with one viable transition 1 -> 2 at rate 0.2, mono-pixel patches,
# so uSAM is selected
grid_coords <- data.table::CJ(lat = seq(5, 95, 10), lon = seq(5, 95, 10))[,
  .(id_coord = .I, lon, lat)
]
data.table::setattr(grid_coords, "epsg", 2056L)
data.table::setattr(grid_coords, "resolution", 10)
clumpy_ctx <- list(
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
    mean_patch_size = 1,
    patch_size_variance = 0,
    patch_elongation = NA_real_
  ),
  grid = evoland.plus:::coords_grid(grid_coords)
)
# the uSAM oracle on a context: id_coord counts from the bottom row of the grid, the allocator
# draws in raster order, from the top row
ctx_oracle <- function(ctx) {
  cells <- ctx$grid[["cells"]][ctx$anterior, on = "id_coord"]
  landscape <- cells[order(cell), id_lulc]
  potential <-
    ctx$potentials[cells, on = "id_coord"] |>
    data.table::dcast(cell ~ id_trans, value.var = "value", fill = 0)
  posterior <- usam_oracle(
    landscape,
    ctx$viable_trans[["id_lulc_anterior"]],
    ctx$viable_trans[["id_lulc_posterior"]],
    as.matrix(potential[, -"cell"])
  )
  cells[, .(id_coord, id_lulc = posterior[cell])]
}
set.seed(3L)
expect_message(
  clumpy_posterior <- alloc_clumpy_spec()$one_period(clumpy_ctx),
  "CLUMPY method: uSAM"
)
set.seed(3L)
# one row per row of the anterior map, in its order
expect_identical(clumpy_posterior, ctx_oracle(clumpy_ctx))
# uSAM meets the quota of 20 cells on average only (Mazy sec. 3.4.1); this realisation has 19
expect_equal(sum(clumpy_posterior[["id_lulc"]] == 2L), 19L)

# a viable transition at a rate of 0 has no positive potential anywhere; it still gets its
# (empty) element, so the other transition is allocated and it changes no cell
zero_rate_ctx <- clumpy_ctx
zero_rate_ctx$anterior <- grid_coords[, .(id_coord, id_lulc = rep(1:2, 50L))]
zero_rate_ctx$viable_trans <- data.table::data.table(
  id_trans = 1:2,
  id_lulc_anterior = 1:2,
  id_lulc_posterior = 2:1
)
zero_rate_ctx$quota <- data.table::data.table(
  id_trans = 1:2,
  rate = c(0, 0.2),
  n_anterior = 50L,
  quota = c(0L, 10L)
)
zero_rate_ctx$potentials <- rbind(
  grid_coords[, .(id_trans = 1L, id_coord, value = 0)],
  zero_rate_ctx$anterior[id_lulc == 2L, .(id_trans = 2L, id_coord, value = 0.2)]
)
zero_rate_ctx$alloc_params <- data.table::data.table(
  id_trans = 1:2,
  mean_patch_size = 1,
  patch_size_variance = 0,
  patch_elongation = NA_real_
)
set.seed(3L)
expect_message(
  zero_rate_posterior <- alloc_clumpy_spec()$one_period(zero_rate_ctx),
  "CLUMPY method: uSAM"
)
set.seed(3L)
expect_identical(zero_rate_posterior, ctx_oracle(zero_rate_ctx))
# class 1 keeps its 50 cells and gains those that left class 2
expect_true(sum(zero_rate_posterior[["id_lulc"]] == 1L) > 50L)

# patches larger than a cell select uPAM, which takes its quota from the rate: 20 cells
patch_ctx <- clumpy_ctx
patch_ctx$alloc_params <- data.table::data.table(
  id_trans = 1L,
  mean_patch_size = 2,
  patch_size_variance = 0,
  patch_elongation = NA_real_
)
set.seed(3L)
expect_message(
  patch_posterior <- alloc_clumpy_spec(area_dist = "normal")$one_period(patch_ctx),
  "CLUMPY method: uPAM"
)
expect_equal(sum(patch_posterior[["id_lulc"]] == 2L), 20L)
# a transition without a mean patch area changes single cells, but still selects uPAM
patch_ctx$alloc_params[, mean_patch_size := NA_real_]
set.seed(3L)
expect_message(
  unobserved_posterior <- alloc_clumpy_spec()$one_period(patch_ctx),
  "CLUMPY method: uPAM"
)
unobserved_patches <-
  evoland.plus:::grid_values(patch_ctx$grid, unobserved_posterior, "id_lulc") |>
  rook_patches(10L)
expect_equal(
  unobserved_patches[c("patch_count", "patch_area_mean")],
  data.frame(patch_count = 20L, patch_area_mean = 1)
)

expect_error(alloc_clumpy_spec(default_elongation = 2), "default_elongation")
expect_error(alloc_clumpy_spec(n_bins = 0), "n_bins")
expect_error(alloc_clumpy_spec(avoid_aggregation = NA), "avoid_aggregation")
expect_true(alloc_clumpy_spec()[["args"]][["avoid_aggregation"]])
