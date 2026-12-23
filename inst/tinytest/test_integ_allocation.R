library(tinytest)

if (!at_home()) {
  exit_file("Integration tests skipped (not at_home)")
}

# The allocation loop around the allocators: prediction, the allocation context, committing
# the land use and the neighbor predictors, runs and their lineage. It is the same for every
# allocator, so the deterministic greedy allocator stands in for all of them; the allocators
# themselves are tested on hand-built contexts in test_alloc_*.R

source(file.path(system.file("tinytest", package = "evoland.plus"), "helper_testdb.R"))
db <- make_test_db()

db$trans_demand_t <- derive_trans_demand_t(db, method = "trend")

test_learner <- mlr3::lrn("classif.featureless", predict_type = "prob")
test_measures <- c("classif.auc")

# test the package's featureless learner fit and append to disk
expect_message(
  db$trans_models_t <- fit_partial_models(
    db,
    learner = test_learner,
    measures = test_measures,
    seed = 1244244
  ),
  "Fitting partial models for 4 transitions..."
)

# Score-select mode: pick best partial model by classif.auc and retrain on full data
expect_message(
  db$trans_models_t <- fit_full_models(
    db,
    select_score = "classif.auc",
    select_maximize = TRUE
  ),
  "Fitting full models for"
)

# helpers: the rows of a run's LULC data in a period, read through the run's lineage
lulc_of <- function(id_run, id_period) {
  db$get_query(
    "select id_coord, id_lulc from {db$get_read_expr('lulc_data_t', id_run = id_run)}
     where id_period = {id_period} order by id_coord"
  )
}
viable <- trans_meta_v(db)[is_viable == TRUE]
# the cells that changed between the anterior and the posterior land use, by transition; the
# anterior land use is the observed period 3 unless given
changes_of <- function(posterior, anterior = lulc_of(0L, 3L)) {
  anterior[posterior, on = "id_coord"][
    id_lulc != i.id_lulc,
    .N,
    by = .(id_lulc_anterior = id_lulc, id_lulc_posterior = i.id_lulc)
  ]
}
# the number of potentials predicted from the anterior land use: one per viable transition and
# cell of its anterior class
n_potentials <- function(anterior) {
  nrow(anterior[viable, on = .(id_lulc = id_lulc_anterior), nomatch = NULL, allow.cartesian = TRUE])
}
# the changes per viable transition, to compare with the quota of the allocation context
changes_by_trans <- function(posterior, anterior = lulc_of(0L, 3L)) {
  changes_of(posterior, anterior)[
    viable,
    on = .(id_lulc_anterior, id_lulc_posterior),
    .(id_trans, N = data.table::fcoalesce(N, 0L))
  ]
}

# --------------------------------------------------------------------------
# allocate(): run 1 predicts its potentials, allocates and commits period 4
# --------------------------------------------------------------------------
expect_equal(nrow(lulc_of(1L, 4L)), 0L)
expect_message(
  allocate(
    db,
    id_periods = 4L,
    allocator = alloc_greedy_spec(),
    select_score = "classif.auc",
    select_maximize = TRUE,
    id_run = 1L
  ),
  "Allocating with greedy (joint): run 1",
  fixed = TRUE
)
expect_equal(nrow(lulc_of(1L, 4L)), 900L)
# only viable transitions happen
expect_true(all(
  changes_of(lulc_of(1L, 4L))[!viable, on = .(id_lulc_anterior, id_lulc_posterior), .N] == 0L
))
# the allocated period does not count as observed
expect_equivalent(derive_trans_meta_t(db, id_run = 1L), db$trans_meta_t)
# the potentials were predicted under the allocated run
expect_equivalent(
  db$get_query("select id_run, count(*) as n from dl_db.trans_pot_t group by id_run"),
  data.table::data.table(id_run = 1L, n = n_potentials(lulc_of(0L, 3L)))
)
# and the view returns each of them as a probability
expect_equal(
  trans_pot_v(db, 4L, id_run = 1L)[, .(n = .N, in_range = all(value >= 0 & value <= 1))],
  data.table::data.table(n = n_potentials(lulc_of(0L, 3L)), in_range = TRUE)
)

# run 3 does not branch off at a period, so it predicts its own potentials
expect_message(
  allocate(
    db,
    id_periods = 4L,
    allocator = alloc_greedy_spec(),
    select_score = "classif.auc",
    select_maximize = TRUE,
    id_run = 3L
  ),
  "Predicting transition potential"
)
expect_equal(nrow(lulc_of(3L, 4L)), 900L)

# force_predict predicts again
expect_message(
  allocate(
    db,
    id_periods = 4L,
    allocator = alloc_greedy_spec(),
    select_score = "classif.auc",
    select_maximize = TRUE,
    id_run = 3L,
    force_predict = TRUE
  ),
  "Predicting transition potential"
)

# --------------------------------------------------------------------------
# several periods: run 2 allocates period 3 from the observed period 2, then period 4 from its
# own period 3, with the neighbor predictors recomputed in between
# --------------------------------------------------------------------------
expect_message(
  allocate(
    db,
    id_periods = 3:4,
    allocator = alloc_greedy_spec(),
    select_score = "classif.auc",
    select_maximize = TRUE,
    id_run = 2L
  ),
  "periods 3 -> 4"
)
# period 4 starts from the run's own allocation of period 3, not from the observed land use
ctx_4 <- evoland.plus:::allocation_context(db, 4L, 2L, 2L)
expect_identical(ctx_4$anterior, lulc_of(2L, 3L))
expect_false(isTRUE(all.equal(lulc_of(2L, 3L), lulc_of(0L, 3L))))
# greedy fills each period's quota exactly
expect_equal(
  changes_by_trans(lulc_of(2L, 3L), anterior = lulc_of(0L, 2L)),
  evoland.plus:::allocation_context(db, 3L, 2L, 2L)$quota[, .(id_trans, N = quota)]
)
expect_equal(
  changes_by_trans(lulc_of(2L, 4L), anterior = lulc_of(2L, 3L)),
  ctx_4$quota[, .(id_trans, N = quota)]
)
# potentials were predicted for both periods under run 2, those of period 4 from the
# neighbor counts in run 2's LULC data of period 3
expect_equal(
  db$get_query(
    "select id_period_post, count(*) as n from dl_db.trans_pot_t where id_run = 2
     group by all order by all"
  ),
  data.table::data.table(
    id_period_post = 3:4,
    n = c(n_potentials(lulc_of(0L, 2L)), n_potentials(lulc_of(2L, 3L)))
  )
)

# --------------------------------------------------------------------------
# a branch: run 4 branches off run 3 at period 4, and allocates on its parent's potentials
# without predicting
# --------------------------------------------------------------------------
db$runs_t <- as_runs_t(rbind(
  db$runs_t,
  list(id_run = 4, parent_id_run = 3, description = "stochastic alloc", id_period_eval_start = 4),
  fill = TRUE
))
alloc_messages <- character()
withCallingHandlers(
  allocate(
    db,
    id_periods = 4L,
    allocator = alloc_greedy_spec(),
    select_score = "classif.auc",
    select_maximize = TRUE,
    id_run = 4L
  ),
  message = function(m) {
    alloc_messages <<- c(alloc_messages, conditionMessage(m))
    invokeRestart("muffleMessage")
  }
)
expect_false(any(grepl("Predicting transition", alloc_messages)))
expect_equal(nrow(lulc_of(4L, 4L)), 900L)
expect_equal(
  db$get_query("select count(*) from dl_db.trans_pot_t where id_run = 4", as_atomic = TRUE),
  0
)

# --------------------------------------------------------------------------
# allocate_one_period(): returns the land use without committing it
# --------------------------------------------------------------------------
n_lulc_before <- db$row_count("lulc_data_t")
expect_message(
  one_period <- allocate_one_period(
    db,
    id_period_post = 4L,
    allocator = alloc_greedy_spec(),
    select_score = "classif.auc",
    select_maximize = TRUE,
    id_run = 4L,
    potentials_ancestor = 1L
  ),
  "Changed [0-9]+ of 900 cells"
)
expect_inherits(one_period, "lulc_data_t")
expect_equivalent(one_period[, .N, by = id_run], data.table::data.table(id_run = 4L, N = 900L))
expect_equal(db$row_count("lulc_data_t"), n_lulc_before)
# greedy is deterministic and fills the quota the context gives every allocator exactly
expect_equal(
  changes_by_trans(one_period),
  evoland.plus:::allocation_context(db, 4L, 4L, 3L)$quota[, .(id_trans, N = quota)]
)

# --------------------------------------------------------------------------
# checkpoint = TRUE checkpoints once after the last period: with a retention of zero, every
# older snapshot is expired. DuckLake cannot unset the option again; nothing below checkpoints
# --------------------------------------------------------------------------
db$runs_t <- as_runs_t(rbind(
  db$runs_t,
  list(id_run = 5, parent_id_run = 3, description = "checkpoint", id_period_eval_start = 4),
  fill = TRUE
))
alloc_run_5 <- function(checkpoint = FALSE) {
  allocate(
    db,
    id_periods = 4L,
    allocator = alloc_greedy_spec(),
    select_score = "classif.auc",
    select_maximize = TRUE,
    id_run = 5L,
    checkpoint = checkpoint
  )
}
count_snapshots <- function() {
  db$get_query("select count(*) from ducklake_snapshots(dl_db)", as_atomic = TRUE)
}
db$execute("call dl_db.set_option('expire_older_than', '0 seconds')")
# allocating one period commits once
snapshots_before <- count_snapshots()
expect_message(alloc_run_5(), "Allocating with greedy")
expect_equal(count_snapshots(), snapshots_before + 1)
# the allocation commits once more, then the checkpoint expires every snapshot before its own
# two: one flushes the inlined rows to files, one merges adjacent files
expect_message(
  alloc_run_5(checkpoint = TRUE),
  "Allocating with greedy"
)
expect_equal(count_snapshots(), 2)

# --------------------------------------------------------------------------
# several runs: run 7 branches off run 6 at period 4, which allocate() reads from runs_t
# --------------------------------------------------------------------------
db$runs_t <- as_runs_t(rbind(
  db$runs_t,
  data.table::data.table(
    id_run = 6:7,
    parent_id_run = c(0L, 6L),
    description = c("trunk", "branch"),
    id_period_eval_start = c(NA, 4L)
  ),
  fill = TRUE
))
expect_message(
  allocate(
    db,
    id_periods = 3:4,
    allocator = alloc_greedy_spec(),
    select_score = "classif.auc",
    select_maximize = TRUE,
    id_run = 6:7
  ),
  "run 7, periods 4\n",
  fixed = TRUE
)
own_periods <- function(id_run) {
  db$get_query(
    "select distinct id_period from dl_db.lulc_data_t where id_run = {id_run} order by all",
    as_atomic = TRUE
  )
}
expect_equal(own_periods(6L), 3:4)
expect_equal(own_periods(7L), 4L)
# the branch starts from the trunk's period 3; greedy then allocates the same period 4
expect_identical(evoland.plus:::allocation_context(db, 4L, 7L, 7L)$anterior, lulc_of(6L, 3L))
expect_equal(lulc_of(7L, 4L), lulc_of(6L, 4L))
# where it branches off, run 7 shares run 6's potentials and allocation context
expect_equal(
  evoland.plus:::allocation_schedule(db, 3:4, 6:7)[, .(
    id_period,
    id_run,
    potentials_run,
    context_run
  )],
  data.table::data.table(
    id_period = c(3L, 4L, 4L),
    id_run = c(6L, 6L, 7L),
    potentials_run = 6L,
    context_run = 6L
  )
)
expect_equal(
  db$get_query("select count(*) from dl_db.trans_pot_t where id_run = 7", as_atomic = TRUE),
  0
)
expect_error(
  allocate(
    db,
    id_periods = 3L,
    allocator = alloc_greedy_spec(),
    select_score = "classif.auc",
    select_maximize = TRUE,
    id_run = 7L
  ),
  "Runs 7 branch off after the last of id_periods"
)

# --------------------------------------------------------------------------
# rng_seed: a seeded run replays its land use whichever runs it is allocated with, and the
# caller's generator is left alone
# --------------------------------------------------------------------------
db$runs_t <- as_runs_t(rbind(
  db$runs_t,
  data.table::data.table(
    id_run = 8:11,
    parent_id_run = 3L,
    description = "clumpy realization",
    rng_seed = c(42L, 42L, 43L, 42L),
    id_period_eval_start = 4L
  ),
  fill = TRUE
))
alloc_clumpy <- function(id_run) {
  suppressMessages(allocate(
    db,
    id_periods = 4L,
    allocator = alloc_clumpy_spec(),
    select_score = "classif.auc",
    select_maximize = TRUE,
    id_run = id_run
  ))
}
set.seed(1)
caller_state <- .Random.seed
alloc_clumpy(8:10)
expect_identical(.Random.seed, caller_state)
# the same seed gives the same land use, a different one another
expect_equal(lulc_of(9L, 4L), lulc_of(8L, 4L))
expect_false(isTRUE(all.equal(lulc_of(10L, 4L), lulc_of(8L, 4L))))
# on its own, a run replays the land use it got within the batch
alloc_clumpy(11L)
expect_equal(lulc_of(11L, 4L), lulc_of(8L, 4L))

# allocate_one_period() allocates several runs on their parent's context, with their seeds
shared <- suppressMessages(allocate_one_period(
  db,
  id_period_post = 4L,
  allocator = alloc_clumpy_spec(),
  select_score = "classif.auc",
  select_maximize = TRUE,
  id_run = c(8L, 10L),
  potentials_ancestor = 1L
))
expect_equal(
  as.data.frame(shared[id_run == 8L, .(id_coord, id_lulc)]),
  as.data.frame(lulc_of(8L, 4L))
)
expect_equal(
  as.data.frame(shared[id_run == 10L, .(id_coord, id_lulc)]),
  as.data.frame(lulc_of(10L, 4L))
)
expect_error(
  allocate_one_period(
    db,
    id_period_post = 4L,
    allocator = alloc_clumpy_spec(),
    select_score = "classif.auc",
    select_maximize = TRUE,
    id_run = c(8L, 1L),
    potentials_ancestor = 1L
  ),
  "if allocating for multiple runs, they must share their ancestor"
)

# on mirai daemons, a seeded run gets the same land use as on the calling process
db$runs_t <- as_runs_t(rbind(
  db$runs_t,
  data.table::data.table(
    id_run = 12:13,
    parent_id_run = 3L,
    description = "clumpy realization on daemons",
    rng_seed = c(42L, 43L),
    id_period_eval_start = 4L
  ),
  fill = TRUE
))
test_daemons(2)
tryCatch(alloc_clumpy(12:13), finally = mirai::daemons(0))
expect_equal(lulc_of(12L, 4L), lulc_of(8L, 4L))
expect_equal(lulc_of(13L, 4L), lulc_of(10L, 4L))

# --------------------------------------------------------------------------
# viability per run (ethzplus/evoland.plus#142): run 20 disallows transition 2 (1 -> 3), which
# its parent allows, and run 21 allows it again under run 20. Each calibrates, predicts and
# allocates with its own set; their ancestors and siblings keep theirs
# --------------------------------------------------------------------------
db$runs_t <- as_runs_t(rbind(
  db$runs_t,
  data.table::data.table(
    id_run = 20:23,
    parent_id_run = c(0L, 20L, 3L, 3L),
    description = c(
      "without 1 -> 3",
      "with 1 -> 3 again",
      "branch without 1 -> 3",
      "branch with its own model"
    ),
    id_period_eval_start = c(NA, NA, 4L, 4L)
  ),
  fill = TRUE
))
db$trans_viability_t <- as_trans_viability_t(data.table::data.table(
  id_run = 20:22,
  id_trans = 2L,
  is_viable = c(FALSE, TRUE, FALSE)
))

# calibration: predictor sets and models for the three transitions run 20 allows; the partial
# models of transition 2 it inherits from run 0 are not refitted
db$trans_preds_t <- derive_trans_preds_t(db, id_run = 20L)
expect_equal(
  sort(unique(db$fetch("trans_preds_t", where = "id_run = 20")[["id_trans"]])),
  c(1L, 3L, 4L)
)
# run 20 still inherits run 0's predictor set of transition 2, which scoring skips
run_20_scores <- suppressMessages(derive_trans_preds_t(
  db,
  id_run = 20L,
  filter = "importance",
  learner = mlr3::lrn("classif.rpart")
))
expect_equal(sort(unique(run_20_scores[["id_trans"]])), c(1L, 3L, 4L))
expect_message(
  db$trans_models_t <- fit_partial_models(
    db,
    learner = test_learner,
    measures = test_measures,
    seed = 1244244,
    id_run = 20L
  ),
  "Fitting partial models for 3 transitions..."
)
expect_message(
  db$trans_models_t <- fit_full_models(db, select_score = "classif.auc", id_run = 20L),
  "Fitting full models for 3 transitions..."
)

# prediction and allocation: run 21 reads the model of transition 2 from run 0
suppressMessages(allocate(
  db,
  id_periods = 4L,
  allocator = alloc_greedy_spec(),
  select_score = "classif.auc",
  select_maximize = TRUE,
  id_run = 20:21
))
own_pot_trans <- function(id_run) {
  db$get_query(
    "select distinct id_trans from dl_db.trans_pot_t where id_run = {id_run} order by all",
    as_atomic = TRUE
  )
}
expect_equal(own_pot_trans(20L), c(1L, 3L, 4L))
expect_equal(own_pot_trans(21L), 1:4)
ctx_20 <- evoland.plus:::allocation_context(db, 4L, 20L, 20L)
expect_equal(ctx_20$viable_trans[["id_trans"]], c(1L, 3L, 4L))
# greedy meets the quota of the allowed transitions, and no cell takes the disallowed one
expect_equal(
  changes_by_trans(lulc_of(20L, 4L)),
  ctx_20$quota[
    viable[, .(id_trans)],
    on = "id_trans",
    .(id_trans, N = data.table::fcoalesce(quota, 0L))
  ]
)
ctx_21 <- evoland.plus:::allocation_context(db, 4L, 21L, 21L)
# transition 2 (1 -> 3) gets its quota from run 0's rate again
expect_equal(
  ctx_21$quota[id_trans == 2L, quota],
  as.integer(round(
    db$trans_demand_t[id_run == 0L & id_period == 4L & id_trans == 2L, rate] *
      lulc_of(0L, 3L)[id_lulc == 1L, .N]
  ))
)
expect_equal(changes_by_trans(lulc_of(21L, 4L)), ctx_21$quota[, .(id_trans, N = quota)])

# trans_rates_v(): the observed periods realize their demand; in period 4, both runs realize
# their quota, and run 20 none of the disallowed transition it still demands
n_anterior <- lulc_area_v(db, 0L)[
  viable,
  .(id_period = id_period + 1L, id_trans, n_cells),
  on = .(id_lulc = id_lulc_anterior)
]
expected_rates <- function(id_run, quota) {
  db$trans_demand_t[n_anterior, on = c("id_period", "id_trans"), nomatch = NULL][
    order(id_period, id_trans),
    .(
      id_run = ..id_run,
      id_period,
      id_trans,
      count_demanded = as.integer(round(rate * n_cells)),
      rate_demanded = rate,
      count_realized = round(rate * n_cells),
      rate_realized = rate
    )
  ][
    quota[viable, on = "id_trans", .(id_period = 4L, id_trans, quota, n_anterior)],
    `:=`(
      count_demanded = data.table::fcoalesce(i.quota, count_demanded),
      count_realized = data.table::fcoalesce(i.quota, 0L),
      rate_realized = data.table::fcoalesce(i.quota / i.n_anterior, 0)
    ),
    on = c("id_period", "id_trans")
  ]
}
expect_equivalent(
  trans_rates_v(db, 20:21),
  rbind(expected_rates(20L, ctx_20$quota), expected_rates(21L, ctx_21$quota))
)

# trans_rate_areas() leaves out the disallowed transition as well: in run 20, class 3 grows by
# transition 4 (2 -> 3) only
expect_equal(
  trans_rate_areas(db, 20L)[id_period == 4L & id_lulc == 3L, area],
  lulc_of(0L, 3L)[id_lulc == 3L, .N] + ctx_20$quota[id_trans == 4L, rate * n_anterior]
)

# a branch with its own overrides or models predicts its own potentials, where run 4 takes
# run 3's
db$trans_models_t <- as_trans_models_t(
  db$fetch("trans_models_t", where = "id_run = 0 and id_trans = 1")[, id_run := 23L]
)
expect_equal(
  evoland.plus:::allocation_schedule(db, 4L, c(4L, 22L, 23L))[,
    .(id_run, potentials_run, context_run)
  ],
  data.table::data.table(
    id_run = c(4L, 22L, 23L),
    potentials_run = c(3L, 22L, 23L),
    context_run = c(3L, 22L, 23L)
  )
)

# --------------------------------------------------------------------------
# the quota is rounded per anterior class: run 24 demands 10.6 + 20.7 cells of class 1, which
# rounded one by one would be 32 of 31.3, and twice 10.5 cells of class 2
# --------------------------------------------------------------------------
db$runs_t <- as_runs_t(rbind(
  db$runs_t,
  data.table::data.table(
    id_run = 24:25,
    parent_id_run = c(0L, 24L),
    description = c("demand of its own", "inherits run 24's demand")
  ),
  fill = TRUE
))
n_period_3 <- lulc_of(0L, 3L)[, .N, keyby = id_lulc][["N"]]
db$trans_demand_t <- as_trans_demand_t(data.table::data.table(
  id_run = 24L,
  id_period = 4L,
  id_trans = 1:4,
  rate = c(10.6, 20.7, 10.5, 10.5) / n_period_3[c(1, 1, 2, 2)]
))
expect_equal(
  evoland.plus:::allocation_context(db, 4L, 24L, 1L)$quota[["quota"]],
  c(10L, 21L, 11L, 10L)
)
expect_equal(trans_rates_v(db, 24L)[id_period == 4L, count_demanded], c(10L, 21L, 11L, 10L))
# equal fractions go to the lowest id_trans; a transition without a rate takes no part
expect_equal(
  evoland.plus:::quota_cells(c(0.5, NA, 0.5), 21L, id_trans = c(3L, 2L, 1L)),
  c(10L, NA, 11L)
)
# run 25 demands all of class 1 for transition 1 and inherits run 24's rate of transition 2, which
# class 1 has no cells left for
db$runs_t <- as_runs_t(rbind(
  db$runs_t,
  data.table::data.table(id_run = 25L, parent_id_run = 24L, description = "too much demand"),
  fill = TRUE
))
db$trans_demand_t <- as_trans_demand_t(
  data.table::data.table(id_run = 25L, id_period = 4L, id_trans = 1L, rate = 1)
)
expect_error(
  evoland.plus:::allocation_context(db, 4L, 25L, 1L),
  paste0(
    "The rates of run 25 out of one class must not sum above 1:\n",
    "  id_period 4, id_lulc_anterior 1: ",
    signif(1 + 20.7 / n_period_3[1], 4)
  ),
  fixed = TRUE
)
# run 24 without the change from class 1 to 3 in period 3 observes a rate of 0, which keeps it
# from inheriting run 0's rate
db$lulc_data_t <- as_lulc_data_t(
  lulc_of(0L, 3L)[
    lulc_of(0L, 2L),
    .(
      id_run = 24L,
      id_coord,
      id_lulc = data.table::fifelse(i.id_lulc == 1L & id_lulc == 3L, 1L, id_lulc)
    ),
    on = "id_coord"
  ][, id_period := 3L]
)
expect_equal(
  derive_trans_demand_t(db, id_run = 24L)[id_period == 3L & id_trans == 2L, rate],
  0
)

# the context of run 0 ignores what run 25 inherits from run 24, and run 4 the allocation
# parameters from run 3; runs 3 and 4 also hold land use of period 4, which it does not read
expect_error(
  allocate_one_period(
    db,
    id_period_post = 4L,
    allocator = alloc_greedy_spec(),
    select_score = "classif.auc",
    select_maximize = TRUE,
    id_run = c(4L, 25L),
    potentials_ancestor = 2L
  ),
  "alloc_params_t: runs 3\n  lulc_data_t: runs 24\n  trans_demand_t: runs 24\n  Allocate"
)

# --------------------------------------------------------------------------
# potentials that cannot meet the demand: run 30 holds its own potentials of period 4, those of
# transition 1 (quota 35) first on 10 cells only, then on none
# --------------------------------------------------------------------------
db$runs_t <- as_runs_t(rbind(
  db$runs_t,
  data.table::data.table(id_run = 30L, parent_id_run = 1L, description = "unreachable demand"),
  fill = TRUE
))
potentials_30 <- db$get_query(
  "select 30 as id_run, id_trans, id_period_post, id_coord, value from dl_db.trans_pot_t
   where id_run = 1 and id_period_post = 4"
)
trans_1_cells <- potentials_30[id_trans == 1L, id_coord]
alloc_unreachable <- function() {
  allocate_one_period(
    db,
    id_period_post = 4L,
    allocator = alloc_greedy_spec(),
    select_score = "classif.auc",
    select_maximize = TRUE,
    id_run = 30L
  )
}
# closing the cells' potentials to at most 1 leaves about 10 cells of expected change
db$trans_pot_t <- as_trans_pot_t(potentials_30[
  id_trans == 1L,
  value := as.numeric(id_coord %in% trans_1_cells[1:10])
])
expect_error(alloc_unreachable(), "id_trans 1: 35 cells demanded, 10 reachable")
# no cell with a positive potential reaches nothing
db$trans_pot_t <- as_trans_pot_t(potentials_30[id_trans == 1L, value := 0])
expect_error(alloc_unreachable(), "id_trans 1: 35 cells demanded, 0 reachable")

# --------------------------------------------------------------------------
# Argument checks
# --------------------------------------------------------------------------
expect_error(
  allocate(
    db,
    id_periods = c(1L, 3L),
    allocator = alloc_greedy_spec(),
    select_score = "classif.auc",
    select_maximize = TRUE
  ),
  "id_periods must be contiguous"
)
expect_error(
  allocate(
    db,
    id_periods = 4L,
    allocator = alloc_greedy_spec(),
    select_score = "classif.auc",
    select_maximize = TRUE,
    id_run = c(1L, 1L)
  ),
  "id_run must be distinct integers"
)
expect_error(
  allocate(
    db,
    id_periods = 4L,
    allocator = alloc_greedy_spec(),
    select_score = "classif.auc",
    select_maximize = TRUE,
    id_run = 0:1
  ),
  "Cannot allocate into root runs: 0."
)
expect_error(
  allocate_one_period(
    db,
    id_period_post = 4L,
    allocator = alloc_greedy_spec(),
    select_score = "classif.auc",
    select_maximize = TRUE,
    id_run = 4L,
    potentials_ancestor = 5L
  ),
  "Run 4 has no ancestor 5 generations up"
)
expect_error(
  allocate(db, id_periods = 4L, allocator = "clumpy"),
  "allocator must be an allocator specification"
)
expect_error(
  evoland.plus:::new_allocator_spec("x", list(), one_period = function() NULL),
  "one_period must be a function of one argument"
)
