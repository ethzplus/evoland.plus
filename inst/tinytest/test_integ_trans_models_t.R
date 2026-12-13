library(tinytest)

# vanilla R functions
expect_stdout(print(as_trans_models_t()), "Transition Models Table")

# Test creation with data
trans_models_t <- as_trans_models_t(data.table::data.table(
  id_run = 1000L,
  id_trans = 1L,
  learner_id = "classif.featureless",
  learner_params = list(
    list(method = "mode")
  ),
  learner_spec = list(
    charToRaw("learner spec blob")
  ),
  crossval_score = list(
    list(classif.auc = 0.8)
  ),
  crossval_predictions = list(
    charToRaw("predictions blob")
  ),
  learner_full = list(
    charToRaw("full learner blob")
  )
))
expect_equal(nrow(trans_models_t), 1L)
expect_stdout(print(trans_models_t), "With full models")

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
expect_equal(partial_models$learner_id[1], "classif.featureless")
expect_true(all(
  vapply(partial_models$learner_spec, is.raw, logical(1))
))
expect_true(all(
  vapply(partial_models$crossval_predictions, is.raw, logical(1))
))
expect_true(all(
  vapply(partial_models$learner_full, is.null, logical(1))
))

# Test that learner_spec deserializes to an mlr3 Learner
deserialized_spec <- qs2::qs_deserialize(partial_models$learner_spec[[1]])
expect_true(inherits(deserialized_spec, "Learner"))
expect_equal(deserialized_spec$id, "classif.featureless")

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

# Check that both crossval_predictions and learner_full are present
expect_true(all(!vapply(full_models$crossval_predictions, is.null, logical(1))))
expect_true(all(!vapply(full_models$learner_full, is.null, logical(1))))

# Test that learner_full deserializes to a trained mlr3 Learner
deserialized_full <- qs2::qs_deserialize(full_models$learner_full[[1]])
expect_true(inherits(deserialized_full, "Learner"))
expect_false(is.null(deserialized_full$model))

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
expect_equal(nrow(full_direct_t1), 1L)
expect_equal(full_direct_t1$id_trans, 1L)
expect_true(is.raw(full_direct_t1$learner_full[[1]]))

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
expect_true(all(vapply(full_models_direct$crossval_score, names, character(1)) == "no.crossval"))
expect_true(all(vapply(full_models_direct$crossval_predictions, length, integer(1)) == 0L))
# learner_full should be populated
expect_true(all(vapply(full_models_direct$learner_full, is.raw, logical(1))))
deserialized_direct <- qs2::qs_deserialize(full_models_direct$learner_full[[1]])$reset()
expect_equal(deserialized_direct, test_learner)

# Test crossval_plots (requires mlr3viz)
if (!requireNamespace("mlr3viz", quietly = TRUE)) {
  exit_file("mlr3viz not available; skipping crossval_plots tests")
}

db$trans_models_t <- partial_models # overwrite learner_full
plots <- crossval_plots(db)
expect_true(is.list(plots))
expect_equal(length(plots), nrow(db$trans_models_t))
expect_true(all(vapply(plots, inherits, logical(1), "gg")))

# Filter by id_trans
plots_filtered <- crossval_plots(db, id_trans = 2L)
expect_equal(length(plots_filtered), 1L)
plot_trans <- plots_filtered[[1]]
expect_true(inherits(plot_trans, "gg"))
expect_equal(
  plot_trans$data$variable,
  factor(
    c(rep("truth", 210), rep("response", 210)),
    levels = c("truth", "response")
  )
)
expect_equal(
  plot_trans$data$value |> as.character(),
  c(
    rep("FALSE", 205),
    rep("TRUE", 5),
    rep("FALSE", 210)
  )
)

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
expect_message(
  db$trans_models_t <- fit_full_models(db, learner = mlr3::lrn("classif.rpart")),
  "Fitting full"
)
# interrupted at the last transition, a prediction writes none of the others
expect_error(
  withCallingHandlers(
    predict_trans_pot(db, id_period_post = 4, select_score = "no.crossval", select_maximize = TRUE),
    message = function(m) if (grepl("4/4", conditionMessage(m))) stop("interrupted")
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
# the solver's diagnostics come with the demand rates, but are not committed with them
demand_rates <- derive_trans_rates_t(
  db,
  method = "demand",
  targets = data.table::data.table(id_lulc = 1:4, area = c(270, 447, 165, 18))
)
expect_true(is.list(attr(demand_rates, "diagnostics")))
expect_message(db$trans_rates_t <- demand_rates, "'diagnostics' is not atomic")
committed_rates <- db$trans_rates_t
expect_null(attr(committed_rates, "diagnostics"))
expect_equal(committed_rates, demand_rates, check.attributes = FALSE)
expect_equal(
  trans_rate_areas(db)[id_period == 4L, area],
  attr(demand_rates, "diagnostics")[["target_error"]][["area_final"]],
  tolerance = 1e-6
)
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
    db$trans_rates_t[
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
expect_equal(unique(child_partial[["id_run"]]), 2L)
db$trans_models_t <- child_partial
child_full <- suppressMessages(fit_full_models(
  db,
  select_score = "classif.auc",
  select_maximize = TRUE,
  id_run = 2L
))
expect_equal(unique(child_full[["id_run"]]), 2L)
expect_true(all(!vapply(child_full[["learner_full"]], is.null, logical(1L))))
child_scores <- suppressMessages(derive_trans_preds_t(db, filter = "correlation", id_run = 2L))
expect_equal(unique(child_scores[["id_run"]]), 2L)
