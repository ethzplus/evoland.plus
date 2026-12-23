library(tinytest)

# Gate: skip during R CMD check; run with build_install_test()
if (!at_home()) {
  exit_file("Integration tests skipped (not at_home)")
}

# Load fixtures via helper
source(file.path(
  system.file("tinytest", package = "evoland.plus"),
  "helper_testdb.R"
))
db <- make_test_db(
  include_neighbors = FALSE,
  include_trans_preds = TRUE,
  include_alloc_params = FALSE
)

# simple featureless learner for fast, dependency-free testing
test_learner <- mlr3::lrn("classif.featureless", predict_type = "prob")
# measures passed as a character vector of IDs (instead of list of Measure obj)
test_measures <- c("classif.auc", "classif.acc")
# learner that fails with probability=1
error_learner <- mlr3::lrn("classif.debug", error_predict = 1)

# Test fit_partial_models
expect_message(
  db$trans_models_t <- partial_models <- fit_partial_models(
    db,
    learner = test_learner,
    measures = test_measures,
    sample_frac = 0.7,
    seed = 123
  ),
  "Fitting partial models for 4 transitions..."
)
expect_equal(
  partial_models[["crossval_score"]],
  list(
    list(classif.auc = 0.5, classif.acc = 0.8809524),
    list(classif.auc = 0.5, classif.acc = 0.9761905),
    list(classif.auc = 0.5, classif.acc = 0.9796748),
    list(classif.auc = 0.5, classif.acc = 0.9634146)
  ),
  tolerance = 1e-7
)
# which of the serialized columns hold something in every row
filled <- function(models) {
  vapply(
    models[, .(learner_spec, crossval_predictions, learner_full)],
    \(col) all(lengths(col) > 0L),
    logical(1)
  )
}
expect_equal(
  filled(partial_models),
  c(learner_spec = TRUE, crossval_predictions = TRUE, learner_full = FALSE)
)
# learner_spec deserializes to the mlr3 Learner the column names
expect_equal(
  qs2::qs_deserialize(partial_models$learner_spec[[1]])$id,
  partial_models$learner_id[1]
)

# Test fit_full_models in score-select mode (picks best partial model by crossval_score)
expect_message(
  db$trans_models_t <- full_models <- fit_full_models(
    db,
    select_score = "classif.auc",
    select_maximize = TRUE
  ),
  "Fitting full models for"
)

# Test DB round trip
expect_equal(nrow(full_models), 4L)
full_mods_roundtrip <- db$trans_models_t[id_trans == 2L & learner_id == "classif.featureless"]
data.table::setattr(full_mods_roundtrip, "ducklake_db_t_class", NULL)
expect_identical(
  full_mods_roundtrip,
  full_models[id_trans == 2L & learner_id == "classif.featureless"]
)

# cross-validation predictions are kept next to the trained learner
expect_equal(
  filled(full_models),
  c(learner_spec = TRUE, crossval_predictions = TRUE, learner_full = TRUE)
)
expect_false(is.null(qs2::qs_deserialize(full_models$learner_full[[1]])$model))

# Test model selection with minimize criterion
expect_message(
  full_models_min <- fit_full_models(
    db,
    select_score = "classif.acc",
    select_maximize = FALSE
  ),
  "Fitting full models for"
)

# score-select mode narrows to id_trans as well
expect_message(
  full_models_t1 <- fit_full_models(db, select_score = "classif.auc", id_trans = 1L),
  "Fitting full models for 1 transitions"
)
expect_equal(full_models_t1$id_trans, 1L)
expect_error(
  fit_full_models(db, select_score = "classif.bogus"),
  "No candidate with a crossval_score 'classif.bogus' for transition(s): 1, 2, 3, 4",
  fixed = TRUE
)

# fit_partial_models: restricted to id_trans == 1
expect_message(
  partial_t1 <- fit_partial_models(
    db,
    learner = test_learner,
    measures = test_measures,
    sample_frac = 0.7,
    seed = 123,
    id_trans = 1L
  ),
  "Fitting partial models for 1 transitions"
)
expect_equal(partial_t1$id_trans, 1L)

# fit_partial_models: id_period_anterior = 1 holds out the transitions from period 2. With
# the seed fixed, 30% of the 700 training rows (374 from period 1) are scored
expect_message(
  partial_t1_held_out <- fit_partial_models(
    db,
    learner = test_learner,
    measures = test_measures,
    sample_frac = 0.7,
    seed = 123,
    id_trans = 1L,
    id_period_anterior = 1L
  ),
  "Fitting partial models for 1 transitions"
)
n_scored <- function(models) length(qs2::qs_deserialize(models$crossval_predictions[[1L]])$row_ids)
expect_equal(n_scored(partial_t1), 210L)
expect_equal(n_scored(partial_t1_held_out), 113L)

# a sample of the training rows leaves the held-out rows as they are
scored_rows <- function(models) qs2::qs_deserialize(models$crossval_predictions[[1L]])$row_ids
partial_t1_sampled <- suppressMessages(fit_partial_models(
  db,
  learner = test_learner,
  measures = test_measures,
  max_train_rows = 100L,
  seed = 123,
  id_trans = 1L
))
expect_identical(scored_rows(partial_t1_sampled), scored_rows(partial_t1))
expect_equal(partial_t1_sampled$learner_params[[1L]][["max_train_rows"]], 100L)

# fit_full_models (direct mode) with a holdout stores the holdout's scores, here those of the
# same split as partial_t1, along with the model refitted on every row
full_t1_scored <- suppressMessages(fit_full_models(
  db,
  learner = test_learner,
  measures = test_measures,
  holdout = "random",
  seed = 123,
  id_trans = 1L
))
expect_equal(full_t1_scored$crossval_score, partial_t1$crossval_score)
expect_true(is.raw(full_t1_scored$learner_full[[1L]]))

# holding out anterior period 2 scores its 326 rows; it must leave rows to train on
partial_t1_temporal <- suppressMessages(fit_partial_models(
  db,
  learner = test_learner,
  measures = test_measures,
  holdout = 2L,
  id_trans = 1L
))
expect_equal(n_scored(partial_t1_temporal), 326L)
expect_warning(
  suppressMessages(fit_partial_models(
    db,
    learner = test_learner,
    measures = test_measures,
    holdout = 2L,
    id_trans = 1L,
    id_period_anterior = 1L
  )),
  "The holdout periods must split the transitions into training and test rows"
)

# a spatial holdout scores whole blocks: none of them holds a training row. The rows of a
# transition do not depend on its predictors, so the task's blocks match the fit's rows
partial_t1_spatial <- suppressMessages(fit_partial_models(
  db,
  learner = test_learner,
  measures = test_measures,
  holdout = "spatial",
  block_size = 300,
  seed = 123,
  id_trans = 1L
))
task_t1 <- evoland.plus:::trans_task(db, id_trans = 1L, id_pred = 1L, block_size = 300)
row_blocks <- task_t1$backend$data(task_t1$row_ids, c("..row_id", "block"))
is_scored <- row_blocks[["..row_id"]] %in%
  qs2::qs_deserialize(partial_t1_spatial$crossval_predictions[[1L]])$row_ids
expect_true(any(is_scored))
expect_false(any(row_blocks[["block"]][is_scored] %in% row_blocks[["block"]][!is_scored]))
expect_error(
  fit_partial_models(db, learner = test_learner, measures = test_measures, holdout = "spatial"),
  "block_size must be a positive number for a spatial holdout"
)

# fit_partial_models: id_trans must be integers
expect_error(
  fit_partial_models(db, learner = test_learner, measures = test_measures, id_trans = "1"),
  "id_trans must be NULL or integers"
)

# model crashes during execution
expect_warning(
  err_model_t1 <- fit_partial_models(db, learner = error_learner, measures = test_measures),
  "Error from classif.debug->predict()"
)
expect_match(
  err_model_t1[["learner_params"]][[1]][["error_message"]],
  "Error from classif.debug->predict()"
)

# fit_full_models (direct mode): restricted to id_trans == 1
db$trans_preds_t <- derive_trans_preds_t(db)
expect_message(
  full_direct_t1 <- fit_full_models(
    db,
    learner = test_learner,
    id_trans = 1L
  ),
  "Fitting full models for 1 transitions"
)
expect_equal(full_direct_t1$id_trans, 1L)

# fit_full_models (direct mode): id_period_anterior = 1 trains on the 374 rows from period 1
# instead of all 700; a featureless learner's class counts add up to its training rows
expect_message(
  full_direct_t1_held_out <- fit_full_models(
    db,
    learner = test_learner,
    id_trans = 1L,
    id_period_anterior = 1L
  ),
  "Fitting full models for 1 transitions"
)
n_trained <- function(models) sum(qs2::qs_deserialize(models$learner_full[[1L]])$model$tab)
expect_equal(n_trained(full_direct_t1), 700L)
expect_equal(n_trained(full_direct_t1_held_out), 374L)

# fit_full_models (direct mode): a sample of 100 rows draws 50 of the 84 transitions, the
# rarer class, and 50 of the 616 persisting cells. Weighted, its class balance is that of all
# 700 rows, so the predicted probability matches the full fit's; the fit is marked and replays
fit_sampled <- function() {
  suppressMessages(fit_full_models(
    db,
    learner = test_learner,
    max_train_rows = 100L,
    seed = 1L,
    id_trans = 1L
  ))
}
full_direct_t1_sampled <- fit_sampled()
sampled_learner <- qs2::qs_deserialize(full_direct_t1_sampled$learner_full[[1L]])
sampled_rows <- sampled_learner$state$train_task$row_ids
expect_equal(c(table(task_t1$truth(sampled_rows))), c("TRUE" = 50L, "FALSE" = 50L))
class_share <- function(models) {
  tab <- qs2::qs_deserialize(models$learner_full[[1L]])$model$tab
  tab / sum(tab)
}
expect_equal(class_share(full_direct_t1_sampled), class_share(full_direct_t1))
expect_equal(
  full_direct_t1_sampled$learner_params[[1L]][c("max_train_rows", "train_seed")],
  list(max_train_rows = 100L, train_seed = 1L)
)
expect_identical(
  qs2::qs_deserialize(fit_sampled()$learner_full[[1L]])$state$train_task$row_ids,
  sampled_rows
)
# a learner that ignores weights would bias the probabilities of a sample
unweighted_learner <- test_learner$clone()
unweighted_learner$use_weights <- "ignore"
expect_warning(
  suppressMessages(fit_full_models(
    db,
    learner = unweighted_learner,
    max_train_rows = 100L,
    id_trans = 1L
  )),
  "the learner must use weights to train on a sample"
)

# Test error handling - missing learner parameter
expect_error(
  fit_partial_models(
    db,
    measures = test_measures,
    sample_frac = 0.7
  ),
  "argument \"learner\" is missing"
)

# Test error handling - learner is not an mlr3 Learner
expect_error(
  fit_partial_models(
    db,
    learner = "not_a_learner",
    measures = test_measures
  ),
  "learner must be an mlr3 Learner or AutoTuner"
)

# Test coercion: learner with predict_type = "response" should be auto-coerced to "prob"
response_learner <- mlr3::lrn("classif.featureless", predict_type = "response")
expect_equal(response_learner$predict_type, "response")
expect_message(
  fit_partial_models(
    db,
    learner = response_learner,
    measures = test_measures,
    sample_frac = 0.7,
    seed = 123
  ),
  "Fitting partial models"
)
expect_equal(response_learner$predict_type, "prob")

# Test error handling - learner that does not support twoclass.
# No built-in mlr3 learner lacks "twoclass" without extra packages, so we strip
# the property directly to exercise this code path.
multiclass_learner <- mlr3::lrn("classif.featureless")
multiclass_learner$properties <- setdiff(multiclass_learner$properties, "twoclass")
expect_error(
  fit_partial_models(
    db,
    learner = multiclass_learner,
    measures = test_measures
  ),
  "learner must support twoclass classification"
)

# Test error handling - invalid sample_frac
expect_error(
  fit_partial_models(
    db,
    learner = test_learner,
    measures = test_measures,
    sample_frac = 0
  ),
  "sample_frac must be between 0 and 1"
)

expect_error(
  fit_partial_models(
    db,
    learner = test_learner,
    measures = test_measures,
    sample_frac = 1
  ),
  "sample_frac must be between 0 and 1"
)

# Test error handling - missing trans_models_t for full model fitting (score-select mode)
db$delete_from("trans_models_t")
expect_error(
  fit_full_models(
    db,
    select_score = "classif.auc",
    select_maximize = TRUE
  ),
  "trans_models_t is missing"
)

# Test fit function that throws an error: overwrite trans_preds_t
db$commit(
  as_trans_preds_t(data.table::data.table(
    id_run = 0L,
    id_pred = 99999L, # non-existent predictor
    id_trans = 1L
  )),
  "trans_preds_t"
)

expect_warning(
  partial_models_error <-
    fit_partial_models(
      db,
      learner = test_learner,
      measures = test_measures,
      sample_frac = 0.7
    ),
  "No predictor columns: none of the requested id_pred is in pred_meta_t"
)
expect_equal(partial_models_error$learner_id, "classif.featureless")

# Test direct-learner mode: fit_full_models with a learner
db$trans_preds_t <- derive_trans_preds_t(db)
expect_message(
  db$trans_models_t <- full_models_direct <- fit_full_models(db, learner = test_learner),
  "Fitting full models for"
)
# direct mode: crossval_predictions is empty, crossval_score carries the no.crossval
# sentinel so predict_trans_pot() can still select the model
expect_equal(unique(vapply(full_models_direct$crossval_score, names, character(1))), "no.crossval")
expect_equal(
  filled(full_models_direct),
  c(learner_spec = TRUE, crossval_predictions = FALSE, learner_full = TRUE)
)
deserialized_direct <- qs2::qs_deserialize(full_models_direct$learner_full[[1]])$reset()
expect_equal(deserialized_direct, test_learner)

# the partial models have no learner_full
db$trans_models_t <- partial_models

# test prediction and trans rate based potential adjustment
expect_error(
  predict_trans_pot(db, id_period_post = 4, select_score = "classif.auc", select_maximize = TRUE),
  "No fitted model for viable transition(s): 1, 2, 3, 4.",
  fixed = TRUE
)
db$trans_models_t <- err_model_t1 # insert faulty models
expect_error(
  predict_trans_pot(db, id_period_post = 4, select_score = "classif.auc", select_maximize = TRUE),
  "Class: Mlr3ErrorLearnerPredict" # relay captured error
)

# the views of the stored models: a failed fit keeps a row of scores, but has no objects
expect_equal(
  crossval_scores_v(db)[, .(id_trans, learner_id, measure, score)],
  data.table::rowwiseDT(
    id_trans=, learner_id=, measure=, score=,
    1L, "classif.debug", NA, NA,
    1L, "classif.featureless", "classif.acc", 0.8809524,
    1L, "classif.featureless", "classif.auc", 0.5,
    2L, "classif.debug", NA, NA,
    2L, "classif.featureless", "classif.acc", 0.9761905,
    2L, "classif.featureless", "classif.auc", 0.5,
    3L, "classif.debug", NA, NA,
    3L, "classif.featureless", "classif.acc", 0.9796748,
    3L, "classif.featureless", "classif.auc", 0.5,
    4L, "classif.debug", NA, NA,
    4L, "classif.featureless", "classif.acc", 0.9634146,
    4L, "classif.featureless", "classif.auc", 0.5
  ),
  tolerance = 1e-7
)
expect_equal(
  lapply(
    trans_models_v(db, id_trans = 2L)[, .(learner_spec, crossval_predictions, learner_full)],
    \(col) vapply(col, \(x) class(x)[[1L]], character(1))
  ),
  list(
    learner_spec = c("NULL", "LearnerClassifFeatureless"),
    crossval_predictions = c("NULL", "PredictionClassif"),
    learner_full = c("NULL", "NULL")
  )
)
expect_equal(
  crossval_predictions_v(db, id_trans = 2L),
  data.table::data.table(
    id_run = 0L,
    id_trans = 2L,
    learner_id = "classif.featureless",
    data.table::as.data.table(
      qs2::qs_deserialize(partial_models[id_trans == 2L, crossval_predictions][[1L]])
    )
  )
)
expect_message(
  db$trans_models_t <- fit_full_models(db, learner = mlr3::lrn("classif.rpart")),
  "Fitting full"
)
# interrupted at the last transition, a prediction writes none of the others
expect_error(
  withCallingHandlers(
    predict_trans_pot(db, id_period_post = 4, select_score = "no.crossval", select_maximize = TRUE),
    message = function(m) {
      if (grepl("4/4", conditionMessage(m))) {
        stop("interrupted")
      }
      invokeRestart("muffleMessage")
    }
  ),
  "interrupted"
)
expect_equal(db$row_count("trans_pot_t"), 0L)
expect_message(
  predict_trans_pot(db, id_period_post = 4, select_score = "no.crossval", select_maximize = TRUE),
  "Predicting transition 4/4 (id_trans=4)",
  fixed = TRUE
)
# potentials already in trans_pot_t are reused without a word
expect_silent(
  predict_trans_pot(db, id_period_post = 4, select_score = "no.crossval", select_maximize = TRUE)
)
# potentials already in trans_pot_t (e.g. from an external estimator) need no model: a score
# no model carries does not stop their reuse
expect_silent(
  predict_trans_pot(db, id_period_post = 4, select_score = "classif.bogus", select_maximize = TRUE)
)
# forced, a prediction replaces the stored potentials: a stale row does not survive it
n_potentials <- db$row_count("trans_pot_t")
db$trans_pot_t <- as_trans_pot_t(data.table::data.table(
  id_run = 0L,
  id_trans = 1L,
  id_period_post = 4L,
  id_coord = setdiff(db$coords_t[["id_coord"]], db$trans_pot_t[id_trans == 1L, id_coord])[1L],
  value = 0.5
))
expect_message(
  predict_trans_pot(
    db,
    id_period_post = 4,
    select_score = "no.crossval",
    select_maximize = TRUE,
    force = TRUE
  ),
  "Predicting transition 4/4 (id_trans=4)",
  fixed = TRUE
)
# models are only needed for the transitions left to predict
db$delete_from("trans_models_t", "id_trans = 2")
db$delete_from("trans_pot_t", "id_trans = 4")
expect_message(
  predict_trans_pot(db, id_period_post = 4, select_score = "no.crossval", select_maximize = TRUE),
  "Predicting transition 1/1 (id_trans=4)",
  fixed = TRUE
)
expect_equal(db$row_count("trans_pot_t"), n_potentials)
# the solver's diagnostics come with the demand rates, but are not committed with them
demand_rates <- derive_trans_demand_t(
  db,
  method = "targets",
  targets = data.table::data.table(id_lulc = 1:4, area = c(270, 447, 165, 18))
)
expect_true(is.list(attr(demand_rates, "diagnostics")))
expect_message(db$trans_demand_t <- demand_rates, "'diagnostics' is not atomic")
committed_rates <- db$trans_demand_t
expect_null(attr(committed_rates, "diagnostics"))
expect_equal(committed_rates, demand_rates, check.attributes = FALSE)
expect_equal(
  trans_rate_areas(db)[id_period == 4L, area],
  attr(demand_rates, "diagnostics")[["target_error"]][["area_final"]],
  tolerance = 1e-6
)
# the reachability precheck and the rate bounds behind it are what the demand program used
expect_equal(
  trans_rate_reachability(db)[id_period == max(id_period), .(id_lulc, area_min, area_max)],
  attr(demand_rates, "diagnostics")[["reachability"]][, .(id_lulc, area_min, area_max)],
  tolerance = 1e-6
)
expect_true(trans_rate_bounds(db)[, all(min_rate <= ref_rate & ref_rate <= max_rate)])
# one potential per viable transition and cell of its anterior class in period 3
expect_equal(
  db$row_count("trans_pot_t"),
  nrow(
    db$lulc_data_t[id_period == 3L][
      trans_meta_v(db)[is_viable == TRUE],
      on = .(id_lulc = id_lulc_anterior),
      nomatch = NULL,
      allow.cartesian = TRUE
    ]
  )
)

# the mean potential must scale to the overall prescribed transition rate; run 1 holds no
# potentials or rates of its own, so both fall through to run 0
expect_equal(
  data.table::as.data.table(
    trans_pot_v(db, 4, id_run = 1L)[
      order(id_trans),
      .(rate = mean(value)),
      by = id_trans
    ]
  ),
  data.table::as.data.table(
    db$trans_demand_t[
      id_period == 4L
    ][
      order(id_trans),
      .(id_trans, rate)
    ]
  )
)

# under a child run, fitting and filtering inherit the base run's predictor sets but label
# their results with the child run, so they cannot overwrite the base run's
expect_equal(evoland.plus:::get_lineage(db$runs_t, 2L), c(2L, 0L))
expect_equal(unique(db$fetch("trans_preds_t", id_run = 2L)[["id_run"]]), 0L)
child_partial <- suppressMessages(fit_partial_models(
  db,
  learner = test_learner,
  measures = test_measures,
  seed = 1L,
  id_run = 2L
))
db$trans_models_t <- child_partial
child_full <- suppressMessages(fit_full_models(
  db,
  select_score = "classif.auc",
  select_maximize = TRUE,
  id_run = 2L
))
expect_true(filled(child_full)[["learner_full"]])
child_scores <- suppressMessages(derive_trans_preds_t(
  db,
  filter = "importance",
  learner = mlr3::lrn("classif.rpart"),
  id_run = 2L
))
expect_equal(
  lapply(list(child_partial, child_full, child_scores), \(x) unique(x[["id_run"]])),
  list(2L, 2L, 2L)
)
# each model once, under the run it was fitted for; the child run uses its own models
expect_equal(
  unique(trans_models_v(db, id_trans = 1L)[, .(id_run, id_run_users)], by = "id_run"),
  data.table::data.table(id_run = c(0L, 2L), id_run_users = list(c(0L, 1L, 3L), 2L))
)

# scores are stored as text but compared as numbers: "5e-04" sorts above "0.5" as text
db$trans_models_t <- data.table::copy(child_partial[id_trans == 1L])[,
  `:=`(learner_id = "rival", crossval_score = list(list(classif.auc = 5e-04)))
]
expect_equal(
  suppressMessages(fit_full_models(db, select_score = "classif.auc", id_trans = 1L, id_run = 2L))[[
    "crossval_score"
  ]],
  child_partial[id_trans == 1L][["crossval_score"]]
)

# a candidate that fails to refit does not keep its scores
db$trans_models_t <- data.table::copy(child_partial[id_trans == 1L])[,
  `:=`(
    learner_id = "failing",
    learner_spec = list(qs2::qs_serialize(
      mlr3::lrn("classif.debug", error_train = 1, predict_type = "prob")
    )),
    crossval_score = list(list(classif.auc = 1))
  )
]
expect_warning(
  failed_refit <- suppressMessages(
    fit_full_models(db, select_score = "classif.auc", id_trans = 1L, id_run = 2L)
  ),
  "Error from classif.debug->train()",
  fixed = TRUE
)
expect_equal(failed_refit[["crossval_score"]], list(list()))
