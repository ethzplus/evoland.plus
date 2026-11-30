library(tinytest)

# Statistical properties of the CLUMPY allocators (src/alloc_clumpy.cpp) that Mazy (2022),
# https://theses.hal.science/tel-04382012v1, Ch. 3, claims for uSAM and uPAM. Each check is one
# seeded Monte Carlo run compared with its expectation, within `z_max` standard errors: a
# correct allocator fails a check about once in 16 000 seeds, and the seeds are fixed. The
# deterministic properties are in test_alloc_clumpy.R.

if (!at_home()) {
  exit_file("Monte Carlo tests skipped (not at_home)")
}

z_max <- 4
# TRUE where an observed frequency lies within z_max binomial standard errors of p
within_binomial <- function(frequency, p, n) {
  abs(frequency - p) <= z_max * sqrt(p * (1 - p) / n)
}

# The cells of class 1 on a checkerboard of nrow x ncol cells, the others of class 3, so that
# no two cells of class 1 touch. With avoid_aggregation, uPAM patches never merge, so a
# mono-pixel patch fails next to another one; on the checkerboard none does, and the update is
# seen on its own.
checkerboard <- function(nrow, ncol) {
  is_class_1 <- (rep(seq_len(nrow), each = ncol) + rep(seq_len(ncol), times = nrow)) %% 2L == 0L
  list(landscape = ifelse(is_class_1, 1L, 3L), cells = which(is_class_1))
}
board <- checkerboard(300L, 1000L)

# 150 000 cells of class 1 in three strata of potential, in random order over the board, and a
# transition 1 -> 2 demanded at their mean; the posterior of the cells of class 1
strata <- c(0.02, 0.1, 0.5)
n_stratum <- 50000L
set.seed(1L)
potential <- sample(rep(strata, each = n_stratum))
allocate_strata <- function(seed, method, batch_size = 0L, area_mean = 1, rarefy = TRUE) {
  set.seed(seed)
  evoland.plus:::allocate_clumpy_cpp(
    landscape = board[["landscape"]],
    nrow = 300L,
    ncol = 1000L,
    trans_from = 1L,
    trans_to = 2L,
    prob_cell = list(board[["cells"]]),
    prob_value = list(potential),
    area_mean = area_mean,
    area_var = 0,
    elongation = 0,
    target_rate = mean(strata),
    method = method,
    batch_size = batch_size,
    rarefy = rarefy,
    shuffle = TRUE,
    avoid_aggregation = TRUE,
    area_dist = 1L
  )[board[["cells"]]]
}
# share of changed cells per stratum
changed_by_stratum <- function(posterior) {
  as.numeric(tapply(posterior == 2L, potential, mean))
}

# uSAM is unbiased ####
# Mazy eqs. 3.6 and 3.7, App. 3.B.2: every cell changes with its own potential, so the changed
# cells are distributed over the potentials as the potentials prescribe, and their number is
# the sum of the potentials on average
usam <- allocate_strata(seed = 2L, method = 0L)
expect_true(all(within_binomial(changed_by_stratum(usam), strata, n_stratum)))
expect_true(
  abs(sum(usam == 2L) - sum(potential)) <= z_max * sqrt(sum(potential * (1 - potential)))
)

# with two transitions from one class, each cell goes to either with its potential
set.seed(3L)
two_way <- evoland.plus:::allocate_clumpy_cpp(
  landscape = rep(1L, 40000L),
  nrow = 200L,
  ncol = 200L,
  trans_from = c(1L, 1L),
  trans_to = c(2L, 3L),
  prob_cell = list(1:40000, 1:40000),
  prob_value = list(rep(0.1, 40000L), rep(0.3, 40000L)),
  area_mean = c(1, 1),
  area_var = c(0, 0),
  elongation = c(0, 0),
  target_rate = c(0.1, 0.3),
  method = 0L,
  batch_size = 0L,
  rarefy = TRUE,
  shuffle = TRUE,
  avoid_aggregation = FALSE,
  area_dist = 1L
)
expect_true(all(within_binomial(
  c(mean(two_way == 2L), mean(two_way == 3L)),
  c(0.1, 0.3),
  40000L
)))

# uPAM pivots ####
# Mazy eq. 3.7, App. 3.D: with mono-pixel patches, the pivots are the allocated cells. uPAM
# draws them in repeated MuST passes from a shrinking pool; with the probabilities updated as an
# urn per bin of potential (Mazy & Longaretti 2023, App. D.3, E.2.3), they follow the
# potentials as in uSAM, in one pass over all candidates (batch_size < 0) as in the default
# batches of about 1 % of the pool. Without the update, the cells of high potential, drawn
# early and then gone from the pool, were under-represented (0.4755 instead of 0.5).
upam_one_pass <- allocate_strata(seed = 2L, method = 1L, batch_size = -1L)
expect_true(all(within_binomial(changed_by_stratum(upam_one_pass), strata, n_stratum)))
upam_passes <- allocate_strata(seed = 2L, method = 1L)
expect_true(all(within_binomial(changed_by_stratum(upam_passes), strata, n_stratum)))
# the quantity is exact all the same: 0.62 / 3 of 150 000 cells
expect_equal(sum(upam_passes == 2L), 31000L)

# The same with continuous potentials, which the update bins: the cells allocated per decile of
# potential against the sum of the potentials in the decile. The quota fixes the total, so the
# binomial standard error is conservative.
# TRUE where counts lie within z_max binomial standard errors of the sums of the potentials p
# in each group, a patch of `area` cells counting as `area` cells drawn together
within_expected <- function(allocated, p, group, area = 1) {
  expected <- tapply(p, group, sum)
  abs(tapply(allocated, group, sum) - expected) <=
    z_max * sqrt(area * tapply(p * (1 - p), group, sum))
}
deciles <- function(p) cut(p, stats::quantile(p, 0:10 / 10), include.lowest = TRUE, labels = FALSE)
set.seed(1L)
continuous <- stats::runif(150000L, 0, 0.6)
set.seed(2L)
upam_continuous <- evoland.plus:::allocate_clumpy_cpp(
  landscape = board[["landscape"]],
  nrow = 300L,
  ncol = 1000L,
  trans_from = 1L,
  trans_to = 2L,
  prob_cell = list(board[["cells"]]),
  prob_value = list(continuous),
  area_mean = 1,
  area_var = 0,
  elongation = 0,
  target_rate = mean(continuous),
  method = 1L,
  batch_size = 0L,
  rarefy = TRUE,
  shuffle = TRUE,
  avoid_aggregation = TRUE,
  area_dist = 1L
)[board[["cells"]]]
expect_true(all(within_expected(upam_continuous == 2L, continuous, deciles(continuous))))

# two transitions from one class (Mazy & Longaretti 2023, App. D.3.4) share joint bins of their
# potentials, and one MuST draw per cell decides between them
set.seed(1L)
continuous_two <- list(stats::runif(150000L, 0, 0.4), stats::runif(150000L, 0, 0.2))
set.seed(3L)
upam_two_way <- evoland.plus:::allocate_clumpy_cpp(
  landscape = board[["landscape"]],
  nrow = 300L,
  ncol = 1000L,
  trans_from = c(1L, 1L),
  trans_to = c(2L, 3L),
  prob_cell = rep(list(board[["cells"]]), 2L),
  prob_value = continuous_two,
  area_mean = c(1, 1),
  area_var = c(0, 0),
  elongation = c(0, 0),
  target_rate = vapply(continuous_two, mean, numeric(1)),
  method = 1L,
  batch_size = 0L,
  rarefy = TRUE,
  shuffle = TRUE,
  avoid_aggregation = TRUE,
  area_dist = 1L
)[board[["cells"]]]
expect_true(all(within_expected(
  upam_two_way == 2L,
  continuous_two[[1L]],
  deciles(continuous_two[[1L]])
)))
expect_true(all(within_expected(
  upam_two_way == 3L,
  continuous_two[[2L]],
  deciles(continuous_two[[2L]])
)))

# The bins are joint so that a cell taken by one transition gives the probability another loses
# back to cells with the same potentials for both. B, independent of A, is allocated alike
# where A is high and where it is low; with bins per transition, the cells A took, mostly where
# it is high, gave B's probability back to all the cells of the same bin of B, so that B was
# allocated on 0.121 of the cells where A is high and 0.180 where it is low, instead of 0.150.
set.seed(1L)
is_high <- stats::runif(40000L) < 0.5
crossed <- list(ifelse(is_high, 0.6, 0.02), stats::runif(40000L, 0, 0.3))
board_crossed <- checkerboard(200L, 400L)
set.seed(5L)
upam_crossed <- evoland.plus:::allocate_clumpy_cpp(
  landscape = board_crossed[["landscape"]],
  nrow = 200L,
  ncol = 400L,
  trans_from = c(1L, 1L),
  trans_to = c(2L, 3L),
  prob_cell = rep(list(board_crossed[["cells"]]), 2L),
  prob_value = crossed,
  area_mean = c(1, 1),
  area_var = c(0, 0),
  elongation = c(0, 0),
  target_rate = vapply(crossed, mean, numeric(1)),
  method = 1L,
  batch_size = 0L,
  rarefy = TRUE,
  shuffle = TRUE,
  avoid_aggregation = TRUE,
  area_dist = 1L
)[board_crossed[["cells"]]]
expect_true(all(within_binomial(
  tapply(upam_crossed == 3L, is_high, mean),
  tapply(crossed[[2L]], is_high, mean),
  as.vector(table(is_high))
)))

# With patches, a patch counts as cells of its pivot's bin (App. E.2.3), so it is the pivots
# that follow the potentials. They are seen in the cells where every patch lies in the block of
# its pivot: blocks of 9 x 9 cells of class 1, walled by class 3 and with a potential each,
# patches of 4 cells. Where patches avoid each other, the cells of failed patches leave the pool
# without using up their bin's expected count, which raises the probability of the cells left
# there; without the update, blocks of high potential, where patches crowd and fail, were
# allocated less than their potential.
block_row <- rep(0:299, each = 500L)
block_col <- rep(0:499, times = 300L)
is_wall <- block_row %% 10L == 0L | block_col %% 10L == 0L
block_cells <- which(!is_wall)
set.seed(1L)
block_potential <- stats::runif(30L * 50L, 0.02, 0.3)[
  (block_row[block_cells] %/% 10L) * 50L + block_col[block_cells] %/% 10L + 1L
]
for (avoid_aggregation in c(TRUE, FALSE)) {
  set.seed(4L)
  upam_blocks <- evoland.plus:::allocate_clumpy_cpp(
    landscape = ifelse(is_wall, 3L, 1L),
    nrow = 300L,
    ncol = 500L,
    trans_from = 1L,
    trans_to = 2L,
    prob_cell = list(block_cells),
    prob_value = list(block_potential),
    area_mean = 4,
    area_var = 0,
    elongation = 0.5,
    target_rate = mean(block_potential),
    method = 1L,
    batch_size = 0L,
    rarefy = TRUE,
    shuffle = TRUE,
    avoid_aggregation = avoid_aggregation,
    area_dist = 1L
  )
  expect_true(all(within_expected(
    upam_blocks[block_cells] == 2L,
    block_potential,
    deciles(block_potential),
    area = 4
  )))
}

# Aggregation avoidance displaces change where cells of high potential are dense relative to
# the quota. Mono-pixel patches on 100 x 100 cells, the left half at 0.5 and the right half at
# 0.05: an unbiased sample changes half the cells on the left, and many of them touch. With
# avoidance, no two changed cells may touch, so the left half gets about 0.37, far beyond the
# binomial error of 0.007, and the rest goes to the right half, with a warning that it was
# moved. Without it, the same pivots and update place the change as the potentials prescribe,
# and as no patch fails, nothing is moved.
dense_col <- rep(1:100, times = 100L)
dense <- ifelse(dense_col <= 50L, 0.5, 0.05)
allocate_dense <- function(avoid_aggregation) {
  set.seed(7L)
  evoland.plus:::allocate_clumpy_cpp(
    landscape = rep(1L, 10000L),
    nrow = 100L,
    ncol = 100L,
    trans_from = 1L,
    trans_to = 2L,
    prob_cell = list(1:10000),
    prob_value = list(dense),
    area_mean = 1,
    area_var = 0,
    elongation = 0,
    target_rate = mean(dense),
    method = 1L,
    batch_size = 0L,
    rarefy = TRUE,
    shuffle = TRUE,
    avoid_aggregation = avoid_aggregation,
    area_dist = 1L
  )
}
expect_silent(merging <- allocate_dense(avoid_aggregation = FALSE))
expect_true(all(within_binomial(tapply(merging == 2L, dense, mean), c(0.05, 0.5), 5000L)))
expect_warning(avoiding <- allocate_dense(avoid_aggregation = TRUE), "moved to cells of other")
expect_false(within_binomial(mean(avoiding[dense == 0.5] == 2L), 0.5, 5000L))

# rarefaction ####
# Mazy eqs. 3.11 and 3.12, Fig. 3.2: a pivot grows into a patch of E(sigma) cells on average,
# so the pivot probability is the potential over E(sigma). Seen on the single MuST pass of
# uSAM, where pivots are the changed cells: with a mean area of 4, a quarter of the potentials
rarefied <- allocate_strata(seed = 4L, method = 0L, area_mean = 4)
expect_true(all(within_binomial(changed_by_stratum(rarefied), strata / 4, n_stratum)))
not_rarefied <- allocate_strata(seed = 4L, method = 0L, area_mean = 4, rarefy = FALSE)
expect_true(all(within_binomial(changed_by_stratum(not_rarefied), strata, n_stratum)))

# patch areas ####
# Mazy eq. 3.10: the areas of the allocated patches are distributed as prescribed. First the
# samplers: mean and variance of 20 000 areas, which are rounded to whole cells (adding 1/12
# to the variance)
set.seed(5L)
areas <- list(
  lognormal = vapply(1:20000, \(i) evoland.plus:::sample_lognorm_area_cpp(10, 9), integer(1)),
  normal = vapply(1:20000, \(i) evoland.plus:::sample_normal_area_cpp(10, 4), integer(1))
)
expect_equal(mean(areas[["lognormal"]]), 10, tolerance = 0.01)
expect_equal(stats::var(areas[["lognormal"]]), 9 + 1 / 12, tolerance = 0.05)
expect_equal(mean(areas[["normal"]]), 10, tolerance = 0.01)
expect_equal(stats::var(areas[["normal"]]), 4 + 1 / 12, tolerance = 0.05)

# then the patches of an allocation, where they do not merge: 300 x 300 cells, 2 % of them
# demanded in patches of 8 cells on average with a variance of 4, elongation 0.5
allocate_patches <- function(seed, elongation) {
  set.seed(seed)
  posterior <- evoland.plus:::allocate_clumpy_cpp(
    landscape = rep(1L, 90000L),
    nrow = 300L,
    ncol = 300L,
    trans_from = 1L,
    trans_to = 2L,
    prob_cell = list(1:90000),
    prob_value = list(rep(0.02, 90000L)),
    area_mean = 8,
    area_var = 4,
    elongation = elongation,
    target_rate = 0.02,
    method = 1L,
    batch_size = 0L,
    rarefy = TRUE,
    shuffle = TRUE,
    avoid_aggregation = TRUE,
    area_dist = 1L
  )
  ifelse(posterior == 2L, 1L, NA_integer_) |>
    matrix(nrow = 300L)
}
patches <- allocate_patches(seed = 6L, elongation = 0.5)
by_rook <- evoland.plus:::calculate_class_stats_cpp(patches, cellsize = 1, directions = 4L)
# about 1800 cells / 8 patches; the standard error of their mean area is sqrt(4 / 225)
expect_true(abs(by_rook[["patch_area_mean"]] - 8) <= z_max * sqrt(4 / by_rook[["patch_count"]]))
expect_equal(by_rook[["patch_area_variance"]], 4 + 1 / 12, tolerance = 0.25)

# estimated patch parameters ####
# what calculate_class_stats_cpp() measures on an allocation is what the allocation was given.
# The elongation the grower steers towards (Mazy App. 3.I.3.3) is reached on average:
expect_equal(by_rook[["patch_elongation_mean"]], 0.5, tolerance = 0.1)
elongated <-
  allocate_patches(seed = 6L, elongation = 0.8) |>
  evoland.plus:::calculate_class_stats_cpp(cellsize = 1, directions = 4L)
expect_equal(elongated[["patch_elongation_mean"]], 0.8, tolerance = 0.1)
# This needs rook adjacency, which create_alloc_params_t() uses: by queen adjacency, patches
# that touch by a corner count as one, which the grower does not prevent, so fewer and larger
# patches are measured than were allocated.
by_queen <- evoland.plus:::calculate_class_stats_cpp(patches, cellsize = 1)
expect_true(by_queen[["patch_count"]] < by_rook[["patch_count"]])
expect_true(by_queen[["patch_area_mean"]] > by_rook[["patch_area_mean"]])
