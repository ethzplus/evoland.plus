# Domain-specific functionality; generic ducklake_db tests are in test_db_ducklake.R
library(tinytest)

# evoland_db initialization
source(file.path(system.file("tinytest", package = "evoland.plus"), "helper_testdb.R"))
expect_silent(db <- make_test_db())
expect_inherits(db, c("evoland_db", "ducklake_db"))
expect_stdout(print(db, subheaders = "a subheader"), "<evoland_db> Object(.|\n)*a subheader")
# opening a database creates every table, with the types of its list columns although no model
# has been written yet
expect_identical(db$list_tables(), sort(names(evoland.plus:::EVOLAND_SCHEMA)))
expect_equal(
  db$get_query(
    "select data_type from duckdb_columns()
     where database_name = 'dl_db' and table_name = 'trans_models_t' and column_name = 'learner_full'",
    as_atomic = TRUE
  ),
  "BLOB"
)

# pred_data_available_v() has a row per stored predictor, period and run in each run's lineage
# (4 x 5 x 7; neighbor predictors are counted, not stored). Static elevation (1) covers every
# period; population (2) has no data in the extrapolated period 4
available <- pred_data_available_v(db)
expect_equal(nrow(available), 4L * 5L * 7L)
expect_equal(
  available[
    id_run_origin == 0L & id_pred %in% 1:2 & id_period %in% 3:4,
    origin_runperiod_has_data
  ],
  c(TRUE, TRUE, TRUE, FALSE)
)

# derive_alloc_params_t() returns one best estimate per viable transition, for run 1
expect_equal(
  sort(db$fetch("alloc_params_t", id_run = 1L)[["id_trans"]]),
  sort(trans_meta_v(db)[is_viable == TRUE, id_trans])
)
# id_period_post restricts the estimate to the given period pairs; an empty selection errors
expect_error(
  suppressMessages(derive_alloc_params_t(db, id_period_post = -1L)),
  "No observed periods"
)
# a run holding its own copy of the anterior period 2 gets the estimate of run 0, although the
# posterior period 3 it inherits is stored under a lower id_run
db$lulc_data_t <- as_lulc_data_t(
  db$fetch("lulc_data_t", where = "id_run = 0 and id_period = 2")[, id_run := 3L]
)
expect_equal(
  suppressMessages(derive_alloc_params_t(db, id_period_post = 3L, id_run = 3L))[, !"id_run"],
  suppressMessages(derive_alloc_params_t(db, id_period_post = 3L, id_run = 0L))[, !"id_run"]
)
db$delete_from("lulc_data_t", where = "id_run = 3")

# active bindings without tables
active_bindings <-
  Filter(
    function(nm) bindingIsActive(nm, db$.__enclos_env__$self),
    names(db)
  ) |>
  grep(pattern = ".*_t$", x = _, value = TRUE, invert = TRUE)

for (binding in active_bindings) {
  # check that it can be accessed without error and prints something
  expect_stdout(print(db[[binding]]))
}

for (binding in db$list_tables()) {
  # the name of the table binding and the class is the same
  expect_inherits(db[[binding]], binding)
}

db$runs_t <- as_runs_t(list(
  id_run = c(0L, 1L, 2L),
  parent_id_run = c(NA_integer_, 0L, 1L),
  description = c("Base", "Child", "Grandchild")
))

# test that we can overwrite a slice of data within a run
pred_run_0 <- db$pred_data_t
expect_equal(evoland.plus:::get_lineage(db$runs_t, 2L), 2:0)

db$pred_data_t <- added_run_2 <- db$pred_data_t[
  id_pred == 1L,
  .(id_run = 2L, id_period, id_pred, id_coord, value = value + 100L)
]

pred_run_2 <- as_pred_data_t(db$fetch("pred_data_t", id_run = 2L))
# check that the total number of rows across all pred_data_t is increased by added_run_2
expect_equal(
  nrow(pred_run_2) + nrow(added_run_2),
  db$row_count("pred_data_t")
)
expect_equal(nrow(pred_run_0), nrow(pred_run_2))
# the table binding reads every run's rows as stored
expect_equal(nrow(db$pred_data_t), db$row_count("pred_data_t"))

# cannot check equality because of weird class/attribute changes due to
# data.table operations, but we can check that the added rows in run 2 are
# exactly those not in run 0
expect_equivalent(
  added_run_2,
  pred_run_2[
    !pred_run_0, # anti-join to find rows in run 2 not in run 0
    on = c("id_run", "id_period", "id_pred", "id_coord")
  ]
)

# trans_pot_t is keyed per run: the grandchild's write must not replace run 0's rows, and
# each run reads back the nearest slice in its lineage
pots <- function(id_run, value) {
  as_trans_pot_t(data.table::data.table(
    id_run = id_run,
    id_trans = 1L,
    id_period_post = 2L,
    id_coord = 1:3,
    value = value
  ))
}
db$trans_pot_t <- pots(0L, 0.5)
db$trans_pot_t <- pots(2L, 0)
expect_equal(db$fetch("trans_pot_t", id_run = 2L)[["value"]], c(0, 0, 0))
expect_equal(db$fetch("trans_pot_t", id_run = 1L)[["value"]], c(0.5, 0.5, 0.5))

# the run lineage is cached on the connection, yet a run moved under the grandchild by another
# connection reads the grandchild's potentials next, and one moved back inside a transaction
# reads the root's within the transaction
run_3_potential <- function() db$fetch("trans_pot_t", id_run = 3L)[["value"]][[1L]]
before <- run_3_potential()
other <- evoland_db$new(catalog = db$catalog, data_path = db$data_path)
other$runs_t <- other$runs_t[id_run == 3L, parent_id_run := 2L]
moved <- run_3_potential()
in_transaction <- db$transaction({
  db$runs_t <- db$runs_t[id_run == 3L, parent_id_run := 0L]
  run_3_potential()
})
expect_equal(c(before, moved, in_transaction, run_3_potential()), c(0.5, 0, 0.5, 0.5))

# per slice, the nearest ancestor holding it wins for the whole slice. Run 6 reads through 4
# and 5, which was re-parented below 4's former parent: the static elevation (id_pred 1) of
# run 4, which holds it for one cell only, wins over that of 5 and 0
db$runs_t <- as_runs_t(list(id_run = c(0L, 4L:6L), parent_id_run = c(NA, 0L, 0L, 4L)))
db$runs_t <- db$runs_t[id_run == 4L, parent_id_run := 5L]
db$pred_data_t <- as_pred_data_t(rbind(
  added_run_2[, .(id_run = 5L, id_period, id_pred, id_coord, value)],
  added_run_2[1L, .(id_run = 4L, id_period, id_pred, id_coord, value = -1)]
))
expect_equal(
  db$fetch("pred_data_t", id_run = 6L, where = "id_pred = 1"),
  db$fetch("pred_data_t", where = "id_run = 4")
)

# derive_trans_meta_t() counts the observed changes of class and numbers them by class pair
expect_equal(
  derive_trans_meta_t(db),
  data.table::data.table(
    id_trans = 1:4,
    id_lulc_anterior = c(1L, 1L, 2L, 2L),
    id_lulc_posterior = c(2L, 3L, 1L, 3L),
    cardinality = c(84L, 17L, 17L, 30L),
    frequency_rel = c(84, 17, 17, 30) / 148,
    frequency_abs = c(84, 17, 17, 30) / nrow(trans_v(db))
  ),
  check.attributes = FALSE
)

# derive_trans_viability_t() derives a run's rows from thresholds and exclusions; with both
# thresholds, meeting either keeps a transition viable
viable_by <- function(...) derive_trans_viability_t(db, ...)[order(id_trans), is_viable]
expect_equal(viable_by(min_cardinality_abs = 50L), c(TRUE, FALSE, FALSE, FALSE))
expect_equal(viable_by(min_frequency_rel = 0.2), c(TRUE, FALSE, FALSE, TRUE))
expect_equal(
  viable_by(min_cardinality_abs = 50L, min_frequency_rel = 0.2),
  c(TRUE, FALSE, FALSE, TRUE)
)
expect_equal(viable_by(exclude_anterior = 2L, exclude_posterior = 2L), c(FALSE, TRUE, FALSE, FALSE))
expect_equal(derive_trans_viability_t(db, id_run = 2L)[["id_run"]], rep(2L, 4L))

# viability is resolved per run, through its lineage; the defaults are rows of the root run:
# the child disallows transition 1; the grandchild allows it again and disallows 4 instead
db$trans_viability_t <- as_trans_viability_t(list(
  id_run = c(1L, 2L, 2L),
  id_trans = c(1L, 1L, 4L),
  is_viable = c(FALSE, TRUE, FALSE)
))
viable_ids <- function(id_run, id_trans = NULL) {
  evoland.plus:::viable_trans_meta(db, id_trans = id_trans, id_run = id_run)[["id_trans"]]
}
expect_equal(viable_ids(0L), 1:4)
expect_equal(viable_ids(1L), 2:4)
expect_equal(viable_ids(2L), 1:3)
expect_equal(viable_ids(1L, id_trans = 1:2), 2L)

# the predictors of all viable transitions (id_trans = NULL) read the run's set: without the
# transitions out of class 2 (3 and 4), no cell of class 2 is fetched
db$trans_viability_t <- as_trans_viability_t(data.table::data.table(
  id_run = 1L,
  id_trans = 3:4,
  is_viable = FALSE
))
expect_equal(unique(pred_wide_v(db, 1L, id_run = 1L)[["id_lulc_anterior"]]), 1L)
expect_equal(sort(unique(pred_wide_v(db, 1L)[["id_lulc_anterior"]])), 1:2)
db$delete_from("trans_viability_t", where = "id_run <> 0")

# a transition without a row anywhere in the lineage is viable
db$delete_from("trans_viability_t", where = "id_trans = 4")
expect_equal(viable_ids(2L), 1:4)
db$trans_viability_t <- as_trans_viability_t(list(id_run = 0L, id_trans = 4L, is_viable = TRUE))

# lay the land use out as a raster; the table binding keeps the class that terra::rast()
# dispatches on, through subsetting too, while $fetch() returns a plain data.table
expect_equal(
  terra::rast(db$lulc_data_t, coords = db$coords_t)["id_run_0_id_period_1"],
  m <- terra::rast(db$lulc_data_t[id_period == 1L], coords = db$coords_minimal)
)
expect_length(as.vector(m["id_run_0_id_period_1"]), 900L)
expect_equal(
  unique(db$lulc_data_t$id_lulc),
  unique(as.vector(m["id_run_0_id_period_1"]))
)

# add predictor via sugar add_predictor()
somethingelse_data <- data.table::data.table(
  id_coord = db$coords_minimal[, id_coord],
  id_period = 1L,
  value = factor(
    sample(letters[1:5], size = nrow(db$coords_minimal), replace = TRUE),
    levels = letters[1:5]
  )
)

add_predictor(
  db,
  pred_data_raw = somethingelse_data,
  name = "somethingelse",
  fill_value = "a",
  unit = "letters"
)

expect_equivalent(
  as.list(db$pred_meta_t[name == "somethingelse"]),
  list(
    id_pred = 13L,
    name = "somethingelse",
    pretty_name = "somethingelse",
    description = NA_character_,
    orig_format = NA_character_,
    sources = list(data.table::data.table(url = character(), md5sum = character())),
    unit = "letters",
    factor_levels = list(letters[1:5]),
    data_type = factor("factor", levels = c("int", "float", "bool", "factor")),
    fill_value = "a",
    neighbor_relation = list(list())
  )
)

# factor levels are stored as their integer codes
expect_equal(
  db$pred_data_t[id_pred == 13L][order(id_coord), value],
  as.numeric(somethingelse_data[order(id_coord), value])
)

# adding a predictor again under the same name keeps its id_pred and updates its data
add_predictor(
  db,
  pred_data_raw = somethingelse_data[, .(id_coord, id_period, value = factor("e", letters[1:5]))],
  name = "somethingelse",
  fill_value = "a",
  unit = "letters, updated"
)
expect_equivalent(
  as.list(db$pred_meta_t[name == "somethingelse", .(id_pred, unit)]),
  list(13L, "letters, updated")
)
expect_equivalent(
  unique(db$pred_data_t[id_pred >= 13L, .(id_pred, value)]),
  data.table::data.table(id_pred = 13L, value = 5) # "e", the fifth level
)
# other levels would relabel the stored rows
expect_error(
  add_predictor(
    db,
    pred_data_raw = somethingelse_data[1L, .(id_coord, id_period, value = factor("e"))],
    name = "somethingelse",
    fill_value = "a"
  ),
  "The stored data of predictor 'somethingelse' has the factor levels (a, b, c, d, e)",
  fixed = TRUE
)

# neighbor predictors are recognized by their persisted neighbor_relation
expect_equal(
  db$pred_meta_t[name == "id_lulc_1_dist_100_500", neighbor_relation],
  list(list(id_lulc = 1L, distance_min = 100L, distance_max = 500L))
)

# neighbor predictors are counted in the anterior LULC data, here checked against a count in R
neighbor_pred <- db$pred_meta_t[name == "id_lulc_1_dist_100_500", id_pred]
lulc_1 <- db$coords_minimal[db$lulc_data_t[id_period == 1L], on = "id_coord"]
class_1 <- lulc_1[id_lulc == 1L]
distances <- sqrt(outer(lulc_1$lon, class_1$lon, "-")^2 + outer(lulc_1$lat, class_1$lat, "-")^2)
expected_counts <- data.table::data.table(
  id_coord = lulc_1$id_coord,
  value = rowSums(distances > 100 & distances <= 500)
)[value > 0]
expect_equal(
  neighbor_counts_v(db, id_period = 1L)[id_pred == neighbor_pred, .(id_coord, value)],
  expected_counts,
  check.attributes = FALSE
)
predicted <- pred_wide_v(db, 1L)
expect_equal(
  predicted[[paste0("id_pred_", neighbor_pred)]],
  # coordinates without such a neighbor have no count, and take the fill value 0
  expected_counts[predicted, on = "id_coord", data.table::fcoalesce(as.integer(value), 0L)]
)
# also per transition and over several periods; later transitions read what earlier ones cached
for (id_trans in rep(trans_meta_v(db)[is_viable == TRUE, id_trans], 2L)) {
  trained <- pred_wide_v(db, 1:2, id_trans)[id_period_anterior == 1L]
  expect_equal(
    trained[[paste0("id_pred_", neighbor_pred)]],
    expected_counts[trained, on = "id_coord", data.table::fcoalesce(as.integer(value), 0L)]
  )
}
# the points of the anterior class with their class in the following period, which is missing
# after the last period; here with neighbor predictors only
neighbors_only <- pred_wide_v(db, 2:3, 1L, neighbor_pred)
expect_equal(
  names(neighbors_only),
  c(
    "id_coord",
    "id_period_anterior",
    "id_lulc_anterior",
    "id_lulc_posterior",
    paste0("id_pred_", neighbor_pred)
  )
)
expect_equal(
  neighbors_only[id_period_anterior == 2L, .(id_coord, id_lulc_anterior, id_lulc_posterior)],
  trans_v(db)[
    id_period == 3L & id_lulc_anterior == 1L,
    .(id_coord, id_lulc_anterior, id_lulc_posterior)
  ][order(id_coord)],
  check.attributes = FALSE
)
expect_true(all(is.na(neighbors_only[id_period_anterior == 3L, id_lulc_posterior])))
# adding the same neighbor predictors again keeps their id_pred
suppressMessages(add_predictor_neighbors(db, distance_breaks = c(100, 500, 1000)))
expect_equal(db$pred_meta_t[name == "id_lulc_1_dist_100_500", id_pred], neighbor_pred)

# try adding predictor to DB without pred_meta_t
empty_db <- evoland_db$new(tempfile("empty_evolanddb_"))
add_predictor(
  empty_db,
  pred_data_raw = somethingelse_data,
  name = "somethingelse",
  fill_value = "b"
)
expect_equivalent(
  data.table::as.data.table(empty_db$pred_data_t),
  data.table::as.data.table(somethingelse_data[, .(
    id_run = 0L,
    id_period,
    id_pred = 1L,
    id_coord,
    value = as.numeric(value)
  )])
)

# a predictor is read from its slice for the anterior period if it has one, and otherwise from
# its static slice (id_period = 0)
trans_pred_order <- pred_wide_v(db, 1:2, 1L, 1:2)
# there should not be any rows with missing id_pred_1 in fixture
expect_equal(nrow(trans_pred_order[is.na(id_pred_1)]), 0L)
# rows come in a fixed order, so that subsampling replays
expect_identical(
  trans_pred_order[, .(id_coord, id_period_anterior)],
  trans_pred_order[order(id_coord, id_period_anterior), .(id_coord, id_period_anterior)]
)

n_lulc_ant <-
  db$lulc_data_t[
    id_period == 1L
  ][
    db$trans_meta_t,
    .(id_trans, id_lulc),
    on = c(id_lulc = "id_lulc_anterior"),
    # an anterior class has several transitions
    allow.cartesian = TRUE
  ][,
    .N,
    by = "id_trans"
  ]

# elevation (id_pred=1) is static-only in the fixture; we only overwrite it for
# one coordinate point in period 1. all other locations should come back NA in period 1, and
# period 2 still falls back to the static slice.
db$pred_data_t <- as_pred_data_t(data.table::data.table(
  id_run = 0L,
  id_period = 1L,
  id_pred = 1L,
  id_coord = 333L, # a coordinate with id_lulc=1 at id_period=1
  value = -999
))

# get predictor data for the transition starting at id_lulc=1
expect_equal(
  pred_wide_v(db, 1:2, 1L, 1L)[is.na(id_pred_1), .N, by = "id_period_anterior"],
  data.table::data.table(id_period_anterior = 1L, N = n_lulc_ant[id_trans == 1L, N] - 1L)
)
# get predictor data for a transition starting at id_lulc=2 (3: arable -> forest)
expect_equal(
  pred_wide_v(db, 1L, 3L, 1L)[is.na(id_pred_1), .N],
  n_lulc_ant[id_trans == 3L, N] # all rows should be NA
)

# figure_of_merit_v: run 10 holds the initial (period 1) and observed (period 2) land use,
# runs 11 and 12 inherit the initial land use and hold a simulated one. Run 11 has one
# cell of each kind:
# 1: 1 -> 2 simulated as 2 (hit)           2: 1 -> 2 simulated as 1 (miss)
# 3: 1 -> 1 simulated as 2 (false alarm)   4: 1 -> 1 simulated as 1 (correct persistence)
# 5: 2 -> 1 simulated as 3 (wrong hit)     6: 2 -> 2 simulated as 2 (correct persistence)
# Run 12 simulates the observed land use exactly.
db$runs_t <- as_runs_t(list(
  id_run = c(0L, 10L:12L, 19L),
  parent_id_run = c(NA_integer_, 0L, 10L, 10L, NA_integer_),
  description = c("Base", "Observed", "Simulated", "Simulated exactly", "Root without LULC data")
))
fom_lulc <- function(id_run, id_period, id_lulc) {
  as_lulc_data_t(data.table::data.table(id_run, id_period, id_coord = 1:6, id_lulc))
}
fom_initial <- c(1L, 1L, 1L, 1L, 2L, 2L)
fom_observed <- c(2L, 2L, 1L, 1L, 1L, 2L)
fom_simulated <- c(2L, 1L, 2L, 1L, 3L, 2L)
db$lulc_data_t <- fom_lulc(10L, 1L, fom_initial)
db$lulc_data_t <- fom_lulc(10L, 2L, fom_observed)
db$lulc_data_t <- fom_lulc(11L, 2L, fom_simulated)
db$lulc_data_t <- fom_lulc(12L, 2L, fom_observed)

fom <- figure_of_merit_v(db, 1L, 2L, id_run_reference = 10L, id_run_simulated = 11:12)

# trans_v reads one run's lineage: run 11's period 2 against the period 1 it inherits from run 10
expect_equal(
  trans_v(db, id_run = 11L)[id_period == 2L][order(id_coord)],
  data.table::data.table(
    id_period = 2L,
    id_lulc_anterior = c(1L, 1L, 1L, 1L, 2L, 2L),
    id_lulc_posterior = c(2L, 1L, 2L, 1L, 3L, 2L),
    id_coord = 1:6
  )
)
# random allocation within class 1 (4 cells, 2 observed and 2 simulated 1 -> 2) expects one
# hit over a union of 3; class 2 (2 cells, 2 -> 1 observed, 2 -> 3 simulated) no hit over 1.5.
# Run 12 expects 0.5 hits in class 2 (2 -> 1 observed and simulated once each) over 1.5.
expect_equal(
  fom,
  data.table::data.table(
    id_run = 11:12,
    hits = c(1L, 3L),
    wrong_hits = c(1L, 0L),
    misses = c(1L, 0L),
    false_alarms = c(1L, 0L),
    figure_of_merit = c(1 / 4, 1),
    producers_accuracy = c(1 / 3, 1),
    users_accuracy = c(1 / 3, 1),
    figure_of_merit_null = c(1 / 4.5, 1.5 / 4.5)
  )
)

fom_trans <- figure_of_merit_v(
  db,
  1L,
  2L,
  id_run_reference = 10L,
  id_run_simulated = 11L,
  by_transition = TRUE
)
expect_equal(
  fom_trans,
  data.table::data.table(
    id_run = 11L,
    id_lulc_anterior = c(1L, 2L, 2L),
    id_lulc_posterior = c(2L, 1L, 3L),
    observed = c(2L, 1L, 0L),
    simulated = c(2L, 0L, 1L),
    hits = c(1L, 0L, 0L),
    figure_of_merit = c(1 / 3, 0, 0),
    figure_of_merit_null = c(1 / 3, 0, 0)
  )
)
# the exclusion is decided on the reference run 10 alone: class 2 is the initial or observed
# class of cells 1, 2, 5 and 6 there, which leaves cells 3 and 4 (1 -> 1 in run 10). Run 11
# simulates cell 3 as 2, so what remains is one false alarm. Run 12 changes neither cell, which
# leaves every ratio undefined.
fom_excl <- figure_of_merit_v(
  db,
  1L,
  2L,
  id_run_reference = 10L,
  id_run_simulated = 11:12,
  exclude_id_lulc = 2L
)
expect_equal(
  fom_excl,
  data.table::data.table(
    id_run = 11:12,
    hits = 0L,
    wrong_hits = 0L,
    misses = 0L,
    false_alarms = c(1L, 0L),
    figure_of_merit = c(0, NA),
    producers_accuracy = NA_real_,
    users_accuracy = c(0, NA),
    figure_of_merit_null = c(0, NA)
  )
)
fom_excl <- figure_of_merit_v(
  db,
  1L,
  2L,
  id_run_reference = 10L,
  id_run_simulated = 11L,
  exclude_id_lulc = 3L # absent: nothing is left out
)
expect_equal(fom_excl, fom[id_run == 11L])
expect_error(
  figure_of_merit_v(db, 1L, 2L, id_run_reference = 10L, id_run_simulated = c(11L, 19L)),
  "runs 19 have no LULC data for period 2"
)

# lulc_agreement_v on the same cells, against the formulas of Pontius & Millones (2011) and van
# Vliet et al. (2011) on the vectors. Leaving out class 2 leaves cells 3 and 4, whose observed
# land use persists entirely, so that ktransloc has no agreement beyond chance to measure
agreement_oracle <- function(id_run, simulated, keep = TRUE) {
  initial <- fom_initial[keep]
  observed <- fom_observed[keep]
  simulated <- simulated[keep]
  classes <- union(observed, simulated)
  p_observed <- prop.table(table(factor(observed, classes)))
  p_simulated <- prop.table(table(factor(simulated, classes)))
  p_agreeing <- table(factor(observed, classes)[observed == simulated]) / length(observed)
  # transition shares of each initial class, weighted by the class's share of the cells
  weight <- as.vector(prop.table(table(initial)))
  t_observed <- prop.table(table(initial, factor(observed, classes)), 1)
  t_simulated <- prop.table(table(initial, factor(simulated, classes)), 1)
  expected <- sum(weight * t_observed * t_simulated)
  maximum <- sum(weight * pmin(t_observed, t_simulated))
  ratio <- \(x, y) data.table::fifelse(y == 0, NA_real_, x / y)
  data.table::data.table(
    id_run = id_run,
    quantity_disagreement = sum(abs(p_observed - p_simulated)) / 2,
    allocation_disagreement = sum(pmin(p_observed, p_simulated) - p_agreeing),
    ksim = ratio(mean(observed == simulated) - expected, 1 - expected),
    ktransition = ratio(maximum - expected, 1 - expected),
    ktransloc = ratio(mean(observed == simulated) - expected, maximum - expected)
  )
}
expect_equal(
  rbind(
    lulc_agreement_v(db, 1L, 2L, id_run_reference = 10L, id_run_simulated = 11:12),
    lulc_agreement_v(
      db,
      1L,
      2L,
      id_run_reference = 10L,
      id_run_simulated = 11L,
      exclude_id_lulc = 2L
    )
  ),
  rbind(
    agreement_oracle(11L, fom_simulated),
    agreement_oracle(12L, fom_observed),
    agreement_oracle(11L, fom_simulated, keep = 3:4)
  )
)

# trans_similarity_v on the same cells, the first six of the top row: run 12 matches the
# observed 1 -> 2 exactly; run 11 changed cells 1 and 3 where 1 and 2 were observed, so each
# changed cell is either on a change of the other run or one cell away from one
similarity <- trans_similarity_v(
  db,
  1L,
  2L,
  id_run_reference = 10L,
  id_run_simulated = 11:12,
  window_size = 3L
)[id_lulc_anterior == 1L & id_lulc_posterior == 2L]
expect_equal(
  similarity[, .(id_run, n_observed, similarity)],
  data.table::data.table(
    id_run = 11:12,
    n_observed = 2,
    similarity = c((1 + exp(-1 / 2)) / 2, 1)
  )
)
expect_error(
  trans_similarity_v(db, 1L, 5L, id_run_reference = 10L, id_run_simulated = 11L),
  "runs 10 have no LULC data for period 5"
)

# brier_score_v on the same six cells. Run 11 alone has three wrong cells (2, 3, 5),
# each scoring 2: Brier 1. Run 12 is exact: 0. Together (m = 2), cells 2, 3 and 5 are split
# between their observed class and another, (0.5^2 + 0.5^2) - 2 * 0.5 + 1 = 0.5 each, the rest
# 0: Brier 0.25; the fair score removes exactly that split's finite-size penalty, 0.5 each.
# The uniform reference forecasts 1 -> 2 and 1 -> 1 at 0.5 each (2 of 4 cells each), and
# 2 -> 1, 2 -> 2 at 0.5 each: 0.5 on every cell.
expect_equal(
  brier_score_v(
    db,
    1L,
    2L,
    id_run_reference = 10L,
    ensembles = list(run_11 = 11L, run_12 = 12L, both = 11:12),
    changeable_only = FALSE
  ),
  data.table::data.table(
    ensemble = c("run_11", "run_12", "both"),
    n_members = c(1L, 1L, 2L),
    n_cells = 6L,
    brier = c(1, 0, 0.25),
    brier_fair = c(1, 0, 0),
    brier_reference = 0.5,
    skill = c(-1, 1, 0.5),
    skill_fair = c(-1, 1, 1)
  )
)

# per anterior class: class 1 (cells 1-4) and class 2 (cells 5, 6) of the joint ensemble
expect_equal(
  brier_score_v(
    db,
    1L,
    2L,
    id_run_reference = 10L,
    ensembles = 11:12,
    by_anterior = TRUE,
    changeable_only = FALSE
  ),
  data.table::data.table(
    ensemble = "1",
    n_members = 2L,
    id_lulc_anterior = 1:2,
    n_cells = c(4L, 2L),
    brier = 0.25,
    brier_fair = 0,
    brier_reference = 0.5,
    skill = 0.5,
    skill_fair = 1
  )
)

# leaving out class 2, as anterior or observed class, leaves cells 3 and 4: run 11 gets one
# of the two wrong
expect_equal(
  brier_score_v(
    db,
    1L,
    2L,
    id_run_reference = 10L,
    ensembles = 11L,
    changeable_only = FALSE,
    exclude_id_lulc = 2L
  )$brier,
  1
)

# changeable_only scores the cells whose anterior class has a transition viable in the
# reference run: all six here, and only the four of class 1 once run 10 disallows the
# transitions out of class 2 (3 and 4). The viability of the members does not matter
brier_cells <- function() {
  brier_score_v(db, 1L, 2L, id_run_reference = 10L, ensembles = 11:12)$n_cells
}
expect_equal(brier_cells(), 6L)
db$trans_viability_t <- as_trans_viability_t(data.table::data.table(
  id_run = 10L,
  id_trans = 3:4,
  is_viable = FALSE
))
expect_equal(brier_cells(), 4L)
db$trans_viability_t <- as_trans_viability_t(data.table::data.table(
  id_run = 11L,
  id_trans = 1:4,
  is_viable = TRUE
))
expect_equal(brier_cells(), 4L)
db$delete_from("trans_viability_t", where = "id_run in (10, 11)")

# brier_score_v against an independent computation in R, on a random fixture: run 20 holds the
# initial and observed land use of 300 cells in 3 classes, runs 21-25 a simulated one each. Class
# 3 never changes, so its reference forecast is perfect and its skill undefined.
set.seed(138)
n_oracle <- 300L
m_oracle <- 5L
anterior <- sample(1:3, n_oracle, replace = TRUE)
observed <- ifelse(anterior == 3L, 3L, sample(1:3, n_oracle, replace = TRUE))
simulated <- matrix(sample(1:3, n_oracle * m_oracle, replace = TRUE), ncol = m_oracle)
db$runs_t <- as_runs_t(rbind(
  db$runs_t,
  list(id_run = 20:27, parent_id_run = 0L, description = "Brier oracle"),
  fill = TRUE
)[id_run > 20L, parent_id_run := 20L])
oracle_lulc <- function(id_run, id_period, id_lulc, id_coord = seq_len(n_oracle)) {
  as_lulc_data_t(data.table::data.table(id_run, id_period, id_coord, id_lulc))
}
db$lulc_data_t <- oracle_lulc(20L, 1L, anterior)
db$lulc_data_t <- oracle_lulc(20L, 2L, observed)
for (i in seq_len(m_oracle)) {
  db$lulc_data_t <- oracle_lulc(20L + i, 2L, simulated[, i])
}

# forecast: the share of members per class; reference: the observed shares of each anterior
# class's posterior classes
forecast <- sapply(1:3, \(k) rowMeans(simulated == k))
outcome <- outer(observed, 1:3, "==") * 1
reference <- prop.table(table(anterior, factor(observed, levels = 1:3)), 1)[anterior, ]
oracle_cells <- data.table::data.table(
  id_lulc_anterior = anterior,
  brier = rowSums((forecast - outcome)^2),
  brier_fair = rowSums((forecast - outcome)^2) -
    rowSums(forecast * (1 - forecast)) / (m_oracle - 1),
  brier_reference = rowSums((reference - outcome)^2)
)[order(id_lulc_anterior)]
oracle <- function(group = NULL) {
  oracle_cells[,
    .(
      n_cells = .N,
      brier = mean(brier),
      brier_fair = mean(brier_fair),
      brier_reference = mean(brier_reference)
    ),
    by = group
  ][,
    `:=`(
      skill = data.table::fifelse(brier_reference == 0, NA_real_, 1 - brier / brier_reference),
      skill_fair = data.table::fifelse(
        brier_reference == 0,
        NA_real_,
        1 - brier_fair / brier_reference
      )
    )
  ][,
    c(list(ensemble = "1", n_members = m_oracle), .SD)
  ]
}
expect_equal(
  brier_score_v(db, 1L, 2L, 20L, ensembles = 21:25, changeable_only = FALSE),
  oracle()
)
expect_equal(
  brier_score_v(db, 1L, 2L, 20L, ensembles = 21:25, by_anterior = TRUE, changeable_only = FALSE),
  oracle("id_lulc_anterior")
)
expect_true(all(is.na(oracle("id_lulc_anterior")[id_lulc_anterior == 3L, .(skill, skill_fair)])))

# a run listed twice would count twice
expect_error(
  brier_score_v(db, 1L, 2L, 20L, ensembles = c(21L, 21L, 22L), changeable_only = FALSE),
  "must not list a run twice"
)
# run 26 was never allocated: through its lineage it would read the observed land use
expect_error(
  brier_score_v(db, 1L, 2L, 20L, ensembles = list(a = 21L, b = c(22L, 26L))),
  "runs 26 have no LULC data of their own for period 2"
)
expect_error(brier_score_v(db, 1L, 2L, 20L, ensembles = c(21L, 99L)), "not in runs_t: 99")
# the reference run needs land use for both periods
expect_error(
  brier_score_v(db, 1L, 5L, 20L, ensembles = 21L),
  "runs 20 have no LULC data for period 5"
)
# run 27 misses a cell
db$lulc_data_t <- oracle_lulc(27L, 2L, simulated[-1L, 1L], id_coord = seq_len(n_oracle)[-1L])
expect_error(
  brier_score_v(db, 1L, 2L, 20L, ensembles = c(21L, 27L), changeable_only = FALSE),
  "runs 27 for period 2 does not cover all 300 scored cells"
)

# change_frequency_v on the same fixture: per cell, the share of the members holding it that
# changed it from run 20's anterior class, or that put it in class 3. Run 27 lacks cell 1
frequency_lulc <- rbind(
  data.table::data.table(
    id_run = rep(21:25, each = n_oracle),
    id_period_post = 2L,
    id_coord = seq_len(n_oracle),
    id_lulc = c(simulated)
  ),
  data.table::data.table(
    id_run = 27L,
    id_period_post = 2L,
    id_coord = seq_len(n_oracle)[-1L],
    id_lulc = simulated[-1L, 1L]
  )
)
frequency_ensembles <- list(all = 21:25, gap = c(21L, 27L))
frequency_oracle <- function(is_counted) {
  frequency_lulc[
    data.table::data.table(
      ensemble = rep(names(frequency_ensembles), lengths(frequency_ensembles)),
      id_run = unlist(frequency_ensembles)
    ),
    on = "id_run",
    allow.cartesian = TRUE
  ][,
    .(n_members = .N, share = mean(is_counted(id_lulc, anterior[id_coord]))),
    by = .(ensemble, id_period_post, id_coord)
  ] |>
    as_ducklake_db_t(key_cols = c("ensemble", "id_period_post", "id_coord"))
}
expect_equal(
  change_frequency_v(db, 1L, 2L, 20L, ensembles = frequency_ensembles),
  frequency_oracle(`!=`)
)
expect_equal(
  change_frequency_v(db, 1L, 2L, 20L, ensembles = frequency_ensembles, id_lulc_posterior = 3L),
  frequency_oracle(\(id_lulc, anterior) id_lulc == 3L)
)
expect_error(change_frequency_v(db, 1L, 2L, 20L, ensembles = c(21L, 99L)), "not in runs_t: 99")

# toc_auc_v on the same fixture: the Mann-Whitney statistic of the change frequency of runs
# 21-25 against run 20's observed change, tied frequencies at their average rank. Class 3 never
# changes, so its AUC is undefined
mann_whitney <- function(p_change, is_changed) {
  n_changed <- sum(is_changed)
  n_unchanged <- sum(!is_changed)
  if (n_changed == 0L || n_unchanged == 0L) {
    return(NA_real_)
  }
  (sum(rank(p_change)[is_changed]) - n_changed * (n_changed + 1) / 2) / (n_changed * n_unchanged)
}
auc_oracle <- function(group = NULL) {
  data.table::data.table(
    id_lulc_anterior = anterior,
    p_change = rowMeans(simulated != anterior),
    is_changed = observed != anterior
  )[
    order(id_lulc_anterior)
  ][,
    .(n_cells = .N, n_changed = sum(is_changed), auc = mann_whitney(p_change, is_changed)),
    by = group
  ][,
    c(list(ensemble = "1", n_members = m_oracle), .SD)
  ]
}
expect_equal(
  list(
    toc_auc_v(db, 1L, 2L, 20L, ensembles = 21:25, changeable_only = FALSE),
    toc_auc_v(db, 1L, 2L, 20L, ensembles = 21:25, by_anterior = TRUE, changeable_only = FALSE)
  ),
  list(auc_oracle(), auc_oracle("id_lulc_anterior"))
)

# lulc_crosstab_v: observed change within run 10, simulated change of run 11 from the initial
# land use it inherits, and observed against simulated at period 2
expect_equal(
  lulc_crosstab_v(db, 1L, 2L, id_run_anterior = 10L),
  data.table::data.table(
    id_lulc_anterior = c(1L, 1L, 2L, 2L),
    id_lulc_posterior = c(1L, 2L, 1L, 2L),
    n_cells = c(2L, 2L, 1L, 1L)
  )
)
expect_equal(
  lulc_crosstab_v(db, 1L, 2L, id_run_anterior = 11L), # run 11 inherits period 1 from run 10
  data.table::data.table(
    id_lulc_anterior = c(1L, 1L, 2L, 2L),
    id_lulc_posterior = c(1L, 2L, 2L, 3L),
    n_cells = c(2L, 2L, 1L, 1L)
  )
)
expect_equal(
  lulc_crosstab_v(db, 2L, 2L, id_run_anterior = 10L, id_run_post = 11L),
  data.table::data.table(
    id_lulc_anterior = c(1L, 1L, 1L, 2L, 2L),
    id_lulc_posterior = c(1L, 2L, 3L, 1L, 2L),
    n_cells = c(1L, 1L, 1L, 1L, 2L)
  )
)

# lulc_area_v: run 11 inherits period 1 from run 10, and both inherit the other periods of run 0
expect_equal(
  lulc_area_v(db, 10:11)[id_period %in% 1:2],
  data.table::rowwiseDT(
    id_run=, id_period=, id_lulc=, n_cells=, share=,
        10L,         1L,       1L,       4L,  2 / 3,
        10L,         1L,       2L,       2L,  1 / 3,
        10L,         2L,       1L,       3L,  1 / 2,
        10L,         2L,       2L,       3L,  1 / 2,
        11L,         1L,       1L,       4L,  2 / 3,
        11L,         1L,       2L,       2L,  1 / 3,
        11L,         2L,       1L,       2L,  1 / 3,
        11L,         2L,       2L,       3L,  1 / 2,
        11L,         2L,       3L,       1L,  1 / 6
  )
)
expect_equal(lulc_area_v(db)[id_run %in% 10:11], lulc_area_v(db, 10:11))

# a child run deselects an inherited predictor by holding the pair with is_selected = FALSE;
# readers skip it, and the transition's other pairs are still inherited
base_preds <- db$trans_preds_t
child_trans <- base_preds[["id_trans"]][1L]
expect_equal(nrow(base_preds), 48L)
db$runs_t <- as_runs_t(rbind(
  db$runs_t,
  list(id_run = 13L, parent_id_run = 10L, description = "fewer predictors"),
  fill = TRUE
))
expect_message(
  db$trans_preds_t <- base_preds[id_trans == child_trans][-(1:2)][,
    `:=`(id_run = 13L, is_selected = FALSE, score = 1)
  ],
  "Added column\\(s\\) to `trans_preds_t`: score"
)
child_preds <- as_trans_preds_t(db$fetch("trans_preds_t", id_run = 13L))
expect_equal(nrow(child_preds), 48L)
expect_equal(child_preds[id_trans == child_trans & is_selected == TRUE, .N], 2L)
expect_equal(
  child_preds[id_trans != child_trans, .(id_run, id_pred, id_trans, is_selected)],
  base_preds[id_trans != child_trans, .(id_run, id_pred, id_trans, is_selected)]
)
expect_equal(
  grep("^id_pred_", names(pred_wide_v(db, 1L, child_trans, id_run = 13L)), value = TRUE),
  paste0("id_pred_", base_preds[id_trans == child_trans][1:2, id_pred])
)

# derive_trans_preds_t() selects every predictor for every viable transition of the run,
# without writing; assigning it reselects what the run had deselected
run_13 <- derive_trans_preds_t(db, id_run = 13L)
expect_equal(nrow(run_13), nrow(db$pred_meta_t) * data.table::uniqueN(base_preds[["id_trans"]]))
expect_true(all(run_13[["is_selected"]]))
expect_equal(db$row_count("trans_preds_t", where = "id_run = 13"), 10L)
db$trans_preds_t <- run_13
expect_true(all(db$fetch("trans_preds_t", where = "id_run = 13")[["is_selected"]]))

# --------------------------------------------------------------------------
# index of slices: every write above kept it up to date
# --------------------------------------------------------------------------
expect_equal(nrow(stale_slices_v(db)), 0L)
lulc_slices <- function() {
  db$get_query(
    "select id_run, id_period from dl_db.lulc_data_slices_t where id_run >= 90 order by all"
  )
}
two_cells <- function(id_run) {
  as_lulc_data_t(data.table::data.table(
    id_run = id_run,
    id_coord = 1:2,
    id_lulc = 1L,
    id_period = 1L
  ))
}
for (id_run in 90:91) {
  db$lulc_data_t <- two_cells(id_run)
}
expect_equal(lulc_slices(), data.table::data.table(id_run = 90:91, id_period = 1L))
# a slice stays indexed until its last row is gone, so that the run inherits it again
db$delete_from("lulc_data_t", "id_run >= 90 and id_coord = 1")
expect_equal(nrow(lulc_slices()), 2L)
db$delete_from("lulc_data_t", "id_run = 90")
expect_equal(lulc_slices()[["id_run"]], 91L)
# SQL that bypasses the package leaves the index behind
db$execute(
  "insert into dl_db.lulc_data_t by name select 92 as id_run, 1 as id_coord, 1 as id_lulc, 1 as id_period"
)
db$execute("delete from dl_db.lulc_data_t where id_run = 91")
expect_equal(
  stale_slices_v(db)[, .(table_name, problem, id_run, id_period)],
  data.table::data.table(
    table_name = "lulc_data_t",
    problem = c("no data", "not indexed"),
    id_run = 91:92,
    id_period = 1L
  )
)
# a checkpoint brings the index back in line
db$checkpoint()
expect_equal(nrow(stale_slices_v(db)), 0L)
expect_equal(lulc_slices()[["id_run"]], 92L)
