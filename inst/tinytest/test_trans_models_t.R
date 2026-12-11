library(tinytest)

# the empty table is printed along with all others in test_ducklake_db_utils.R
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
