TRANS_MODELS_T <- table_spec(
  "trans_models_t",
  columns = c(
    id_run = "int",
    id_trans = "int",
    learner_id = "char",
    learner_params = "map",
    learner_spec = "list",
    crossval_score = "map",
    crossval_predictions = "list",
    learner_full = "list"
  ),
  descriptions = c(
    id_run = "Foreign key to [runs_t]",
    id_trans = "Foreign key to [trans_meta_t]",
    learner_id = paste(
      "mlr3 twoclass",
      "[LearnerClassif](https://mlr3.mlr-org.com/reference/LearnerClassif.html) key, e.g.",
      "`\"classif.ranger\"`"
    ),
    learner_params = paste(
      "MAP of atomic scalar learner hyperparameters for querying; complete hyperparameters",
      "are captured by `learner_spec`. A model trained on a sample of its rows also holds",
      "`max_train_rows` and, if seeded, `train_seed`, see `fit_full_models()`. A fit that",
      "failed is recorded as a sentinel row whose `learner_params` holds a single",
      "`error_message` entry, and whose `learner_full` is `NULL`"
    ),
    learner_spec = paste(
      "BLOB of serialized untrained mlr3 `Learner`; for AutoTuners, this is the optimal inner",
      "learner after tuning"
    ),
    crossval_score = paste(
      "MAP of cross-validation performance scores (from `prediction$score(measures)`)"
    ),
    crossval_predictions = paste(
      "BLOB of serialized mlr3 `PredictionClassif` on the held-out test split"
    ),
    learner_full = paste(
      "BLOB of serialized trained mlr3 `Learner` fitted on the full dataset, used for",
      "extrapolation"
    )
  ),
  key_cols = c("id_run", "id_trans", "learner_id"),
  partition_cols = "id_run",
  inherit_by = "id_trans"
)

#' Create Transition Models Table
#'
#' Creates a trans_models_t table for storing transition model metadata and
#' serialized model objects. This function creates an empty table with proper
#' structure for storing fitted models via the mlr3 interface.
#'
#' @name trans_models_t
#' @include ducklake_db_utils.R
#'
#' @param x A list or data.frame coercible to a data.table
#'
#' @eval table_spec_rd(TRANS_MODELS_T)
#' @export
as_trans_models_t <- function(x) {
  as_table_t(x, TRANS_MODELS_T)
}

# Validates that `learner` is an mlr3 Learner that supports twoclass classification,
# then coerces its predict_type to "prob". Errors if either check fails.
# Called before dispatching workers so the coerced learner is shared.
coerce_learner_for_classif <- function(learner) {
  stopifnot(
    "learner must be an mlr3 Learner or AutoTuner" = inherits(learner, "Learner"),
    "learner must support twoclass classification" = "twoclass" %in% learner$properties
  )
  if (learner$predict_type != "prob") {
    tryCatch(
      learner$predict_type <- "prob",
      error = function(e) {
        stop(glue::glue(
          "Could not set predict_type = 'prob' on learner '{learner$id}': {e$message}. ",
          "Make sure the learner supports probabilistic predictions."
        ))
      }
    )
  }
  invisible(learner)
}

# The mlr3 task of one transition, shared by the fitting and filtering workers: the selected
# predictors are the features and did_transition the target. id_coord and id_period_anterior
# stay in the task without a role, so that its rows can be split by place and time. With
# `block_size`, each row's cell in a square grid of that size (in the unit of the CRS) is
# added as `block`, for a spatial holdout.
trans_task <- function(
  db,
  id_trans,
  id_pred,
  id_period_anterior = NULL,
  id_run = 0L,
  block_size = NULL
) {
  data <- pred_wide_train_v(
    db,
    id_trans = id_trans,
    id_pred = id_pred,
    id_period_anterior = id_period_anterior,
    id_run = id_run
  )
  if (nrow(data) == 0L) {
    stop(glue::glue("No data for transition {id_trans}"), call. = FALSE)
  }
  # mlr3 uses factors internally also for twoclass classification
  data[, did_transition := factor(did_transition, levels = c("FALSE", "TRUE"))]
  if (!is.null(block_size)) {
    blocks <- db$get_query(
      "select
         id_coord,
         dense_rank() over (
           order by floor(lon / {block_size}), floor(lat / {block_size})
         )::integer as block
       from {db$get_read_expr('coords_t')}"
    )
    data[blocks, on = "id_coord", block := i.block]
  }

  task <- mlr3::as_task_classif(data, target = "did_transition", positive = "TRUE")
  task$set_col_roles(
    intersect(c("id_coord", "id_period_anterior", "block"), names(data)),
    roles = character()
  )
  task
}

# The held-out split of a transition's task as an instantiated mlr3 Resampling, see
# fit_partial_models(). A random holdout is stratified by did_transition; a spatial one
# groups the rows by block instead, as mlr3 cannot stratify grouped rows.
holdout_resampling <- function(task, holdout, sample_frac) {
  if (holdout == "random") {
    task$set_col_roles("did_transition", add_to = "stratum")
  } else if (holdout == "spatial") {
    task$set_col_roles("block", roles = "group")
  }
  if (holdout != "temporal") {
    return(mlr3::rsmp("holdout", ratio = sample_frac)$instantiate(task))
  }
  periods <- task$backend$data(
    task$row_ids,
    c(task$backend$primary_key, "id_period_anterior")
  )
  is_test <- periods[["id_period_anterior"]] == max(periods[["id_period_anterior"]])
  if (all(is_test)) {
    stop("A temporal holdout needs transitions from two anterior periods or more", call. = FALSE)
  }
  mlr3::rsmp("custom")$instantiate(
    task,
    train_sets = list(periods[[1L]][!is_test]),
    test_sets = list(periods[[1L]][is_test])
  )
}

# A weighted case-control sample of at most `max_train_rows` of a task's `row_ids`: the rarer
# class of did_transition in full, up to half of them, and a random sample of the other.
# Undersampling a class shifts a learner's probabilities away from it, and trans_pot_v()
# compares their absolute levels across transitions. Each kept row is therefore weighted by
# the inverse of its class's sampling fraction, so that the weighted rows keep the class
# balance of all `row_ids`; the weights are scaled to a mean of 1. Returns a copy of the task
# holding the kept rows with their weights; the copy shares the data, and the rows of the
# original, such as a holdout's test rows, are left as they are.
subsample_task <- function(task, row_ids, max_train_rows) {
  truth <- task$truth(row_ids)
  n_class <- table(truth)
  rare <- which.min(n_class)
  n_keep <- n_class
  n_keep[rare] <- min(
    n_class[rare],
    max(max_train_rows %/% 2L, max_train_rows - sum(n_class[-rare]))
  )
  n_keep[-rare] <- max_train_rows - n_keep[rare]

  kept <- Map(\(ids, n) ids[sample.int(length(ids), n)], split(row_ids, truth), n_keep)
  weights <- Map(
    \(ids, w) rep(w, length(ids)),
    kept,
    n_class / n_keep * max_train_rows / length(row_ids)
  )

  # sorted, so that the rows reach the learner in the order of pred_wide_train_v()
  sample <-
    data.table::data.table(unlist(kept), unlist(weights)) |>
    data.table::setnames(c(task$backend$primary_key, "weight")) |>
    data.table::setorderv(task$backend$primary_key)
  sampled_task <- task$clone(deep = TRUE)$filter(sample[[1L]])
  sampled_task$cbind(sample)
  sampled_task$set_col_roles("weight", roles = "weights_learner")
  sampled_task
}

# Train a fresh clone of `learner` on `row_ids` of `task`, or on a weighted sample of at most
# `max_train_rows` of them, see subsample_task()
train_trans_learner <- function(learner, task, row_ids, max_train_rows) {
  learner <- learner$clone(deep = TRUE)
  if (is.null(max_train_rows) || length(row_ids) <= max_train_rows) {
    return(learner$train(task, row_ids = row_ids))
  }
  # unweighted, the sample would bias the probabilities
  stopifnot(
    "the learner must use weights to train on a subsample" = learner$use_weights == "use"
  )
  learner$train(subsample_task(task, row_ids, max_train_rows))
}

# The learner_id, learner_params and learner_spec of a trained learner; for an AutoTuner,
# those of its optimal inner learner
learner_meta <- function(learner) {
  if (inherits(learner, "AutoTuner") && !is.null(learner$learner$model)) {
    learner <- learner$learner
  }
  params <- Filter(\(v) is.atomic(v) && length(v) == 1L, learner$param_set$values)
  list(
    learner_id = learner$id,
    learner_params = if (length(params) > 0L) params,
    learner_spec = qs2::qs_serialize(learner$clone(deep = TRUE)$reset())
  )
}

# learner_params without the record of a sample, which describes the fit, not the learner
drop_sample_params <- function(params) {
  params <- params[setdiff(names(params), c("max_train_rows", "train_seed"))]
  if (length(params) > 0L) params
}

# The learner stored by a partial model, to refit it
stored_learner <- function(item) {
  tryCatch(
    qs2::qs_deserialize(item[["learner_spec"]][[1L]]),
    error = function(e) {
      fallback <- do.call(
        mlr3::lrn,
        c(list(item[["learner_id"]]), drop_sample_params(item[["learner_params"]][[1L]]))
      )
      warning(glue::glue(
        "learner_spec deserialization failed for {item[['learner_id']]}: {e$message}; ",
        "falling back to reconstructed learner: {paste(fallback$format(), collapse = ' ')}"
      ))
      fallback
    }
  )
}

# Fit one transition's model, used by fit_partial_models() and fit_full_models(). With a
# holdout, a learner is trained on the training rows and scored on the test rows; with
# `refit`, another is trained on every row and stored as learner_full. Without `learner`,
# the item's stored partial model is refitted and its scores are passed through.
fit_trans_model_worker <- function(
  item,
  db,
  learner = NULL,
  measures = NULL,
  holdout = "none",
  sample_frac = 0.7,
  block_size = NULL,
  max_train_rows = NULL,
  seed = NULL,
  refit = FALSE,
  id_period_anterior = NULL
) {
  tryCatch(
    {
      task <- trans_task(
        db,
        id_trans = item[["id_trans"]],
        id_pred = item[["id_pred"]][[1L]],
        id_period_anterior = id_period_anterior,
        id_run = item[["id_run"]],
        block_size = if (holdout == "spatial") block_size
      )
      if (!is.null(seed)) {
        caller_rng <- get_rng_state()
        on.exit(set_rng_state(caller_rng), add = TRUE)
        set.seed(seed)
      }

      meta <- NULL
      if (is.null(learner)) {
        learner <- stored_learner(item)
        meta <- list(
          learner_id = item[["learner_id"]],
          learner_params = drop_sample_params(item[["learner_params"]][[1L]]),
          learner_spec = item[["learner_spec"]][[1L]]
        )
        crossval <- list(
          crossval_score = item[["crossval_score"]][[1L]],
          crossval_predictions = item[["crossval_predictions"]][[1L]]
        )
      } else if (holdout != "none") {
        resampling <- holdout_resampling(task, holdout, sample_frac)
        trained <- train_trans_learner(
          learner,
          task,
          resampling$train_set(1L),
          max_train_rows
        )
        # scored on every test row, also when the training rows were sampled
        prediction <- trained$predict(task, row_ids = resampling$test_set(1L))
        meta <- learner_meta(trained)
        crossval <- list(
          crossval_score = as.list(prediction$score(measures)),
          crossval_predictions = qs2::qs_serialize(prediction)
        )
      } else {
        # predict_trans_pot() selects models by a score, so an unscored one needs a key
        crossval <- list(crossval_score = list(no.crossval = 1), crossval_predictions = NULL)
      }

      refitted <- if (refit) train_trans_learner(learner, task, task$row_ids, max_train_rows)
      if (is.null(meta)) {
        meta <- learner_meta(refitted)
      }
      if (!is.null(max_train_rows)) {
        # so that a fit on a sample can be told apart, and replayed
        meta[["learner_params"]] <- c(
          meta[["learner_params"]],
          list(max_train_rows = max_train_rows),
          if (!is.null(seed)) list(train_seed = seed)
        )
      }

      data.table::data.table(
        id_run = item[["id_run"]],
        id_trans = item[["id_trans"]],
        learner_id = meta[["learner_id"]],
        learner_params = list(meta[["learner_params"]]),
        learner_spec = list(meta[["learner_spec"]]),
        crossval_score = list(crossval[["crossval_score"]]),
        crossval_predictions = list(crossval[["crossval_predictions"]]),
        learner_full = list(if (refit) qs2::qs_serialize(refitted))
      )
    },
    error = function(e) {
      warning(glue::glue(
        "Error fitting model for transition {item[['id_trans']]}: {e$message}"
      ))
      data.table::data.table(
        id_run = item[["id_run"]],
        id_trans = item[["id_trans"]],
        # an AutoTuner's id, e.g. classif.rpart.tuned
        learner_id = if (is.null(learner)) item[["learner_id"]] else learner$id,
        learner_params = list(list(error_message = conditionMessage(e))),
        learner_spec = list(NULL),
        crossval_score = list(list()),
        crossval_predictions = list(NULL),
        learner_full = list(NULL)
      )
    }
  )
}

# Checks the arguments shared by fit_partial_models() and fit_full_models(); returns the
# measures as a list of Measure objects
check_fit_args <- function(
  measures,
  holdout,
  sample_frac,
  block_size,
  max_train_rows,
  id_run
) {
  if (is.character(measures)) {
    measures <- mlr3::msrs(measures)
  }
  stopifnot(
    "id_run must be a single integer" = is_scalar_integerish(id_run),
    "measures must be a non-empty character vector or list of Measure objects" = {
      holdout == "none" ||
        (length(measures) > 0L && all(vapply(measures, inherits, logical(1), "Measure")))
    },
    "sample_frac must be between 0 and 1" = sample_frac > 0 && sample_frac < 1,
    "block_size must be a positive number for a spatial holdout" = holdout != "spatial" ||
      (is_scalar_numeric(block_size) && block_size > 0),
    "max_train_rows must be NULL or a positive integer" = is.null(max_train_rows) ||
      (is_scalar_integerish(max_train_rows) && max_train_rows > 0)
  )
  measures
}

#' @describeIn trans_models_t Fit partial (cross-validation) models for each viable
#' transition; returns a [trans_models_t] object with one row per viable transition,
#' containing the learner identity, serialized spec, cross-validation scores
#' (`crossval_score`), and serialized held-out predictions (`crossval_predictions`).
#' @param db [evoland_db] instance to query for transitions and predictor data
#' @param learner An mlr3 `Learner` or `AutoTuner` object that supports twoclass
#'   classification. Its `predict_type` is coerced to `"prob"` if not already set.
#'   A deep clone is trained for each transition. For `AutoTuner`, the optimal inner
#'   learner is extracted after tuning on the training rows of the holdout.
#' @param measures Either a character vector of mlr3 measure IDs
#'   (e.g. `c("classif.auc", "classif.acc")`) or a list of instantiated mlr3
#'   `Measure` objects (e.g. `list(mlr3::msr("classif.auc"))`), to score the held-out rows.
#'   Character IDs are converted via `mlr3::msrs()` internally. Results are written to
#'   `crossval_score`.
#' @param holdout Character, how the held-out rows are chosen. Land use change is clustered
#'   in space and time, so rows held out at random have neighbors in space or time among the
#'   training rows, and their scores tend to be optimistic about predicting new places or
#'   periods.
#'   - `"none"`: no holdout, so no scores; only for `fit_full_models()`, its default.
#'   - `"random"`: a random holdout, stratified by `did_transition`; the default of
#'     `fit_partial_models()`.
#'   - `"temporal"`: train on the earlier anterior periods, test on the latest one; needs
#'     transitions from two anterior periods or more.
#'   - `"spatial"`: a random holdout of square blocks of `block_size`, each block in either
#'     the training or the test rows. Not stratified, so a test set may lack transitions
#'     when they are rare and the blocks few.
#' @param sample_frac Numeric between 0 and 1, the fraction of rows to train on in a
#'   random holdout, or of blocks in a spatial one; the rest is held out for scoring.
#'   Default 0.7. Unused by `holdout = "temporal"`.
#' @param block_size Numeric, the side of the blocks of a spatial holdout, in the unit of
#'   the CRS of [coords_t]. Required by `holdout = "spatial"` and ignored otherwise.
#' @param max_train_rows Optional integer, the most rows a learner is trained on, to bound
#'   the cost of fitting on large domains. `NULL` (default) trains on every row. Rows held out
#'   for scoring are never sampled. When there are more training rows, the learner is
#'   trained on a case-control sample: the rarer class of `did_transition` in full, up to
#'   half of `max_train_rows`, and a random sample of the other class. Each row is weighted
#'   by the inverse of its class's sampling fraction, so that the predicted probabilities
#'   keep the level of a fit on every row, which [trans_pot_v()] relies on to compare
#'   transitions; the learner must therefore support weights (`"weights"` in its
#'   `$properties`). Down- or upsampling from mlr3pipelines (e.g. `po("classbalancing")`) can
#'   be passed as part of a `GraphLearner` instead, but does not weight the rows, so it
#'   shifts the probabilities. The fit records `max_train_rows` and, if given, `seed` (as
#'   `train_seed`) in `learner_params`.
#' @param seed Optional integer seed, set before each transition's fit, so that the held-out
#'   split, the sample of `max_train_rows`, and a learner drawing from R's random number
#'   generator replay.
#' @param compute Name of the mirai compute profile to run on, see [map_evoland()]: on its
#'   daemons when they are set, serially otherwise.
#' @param id_trans Optional integer vector of transition IDs; only these transitions are
#'   fitted. `NULL` (default) fits every viable transition.
#' @param id_period_anterior Optional integer vector of anterior period IDs; only the
#'   transitions observed from these periods are used for training and scoring, e.g. to
#'   hold out the last observed transition for a backcast. `NULL` (default) uses every
#'   observed period. For refitted partial models, this should match what was passed to
#'   `fit_partial_models()`.
#' @param id_run Integer; the run to fit for. Its predictor selection is read through its
#'   lineage, and the models are labelled with it.
#' @export
fit_partial_models <- function(
  db,
  learner,
  measures,
  holdout = c("random", "temporal", "spatial"),
  sample_frac = 0.7,
  block_size = NULL,
  max_train_rows = NULL,
  seed = NULL,
  compute = "default",
  id_trans = NULL,
  id_period_anterior = NULL,
  id_run = 0L
) {
  holdout <- match.arg(holdout)
  measures <- check_fit_args(measures, holdout, sample_frac, block_size, max_train_rows, id_run)
  viable_trans <- selected_trans_preds_nested(db, id_trans, id_run)
  coerce_learner_for_classif(learner)
  stopifnot("No viable transitions" = nrow(viable_trans) > 0L)

  message(glue::glue("Fitting partial models for {nrow(viable_trans)} transitions..."))

  viable_trans |>
    split(by = c("id_run", "id_trans")) |>
    map_evoland(
      items = _,
      worker_fun = fit_trans_model_worker,
      parent_db = db,
      compute = compute,
      learner = learner,
      measures = measures,
      holdout = holdout,
      sample_frac = sample_frac,
      block_size = block_size,
      max_train_rows = max_train_rows,
      seed = seed,
      id_period_anterior = id_period_anterior
    ) |>
    data.table::rbindlist() |>
    as_trans_models_t()
}

#' @describeIn trans_models_t Fit full models (trained on the complete dataset) for each
#' viable transition and return a [trans_models_t] object with `learner_full` populated.
#' Two mutually exclusive modes are supported:
#' - **Direct-learner mode** (`learner` provided, `select_score` omitted): a fresh clone of
#'   `learner` is trained on the full data for each transition. Does not require a prior
#'   call to [fit_partial_models()]. With a `holdout` and `measures`, the learner is first
#'   scored on the holdout, as by [fit_partial_models()]. Without, `crossval_predictions`
#'   is `NULL` and `crossval_score` holds the sentinel `no.crossval = 1`, so that the model
#'   stays selectable by [predict_trans_pot()].
#' - **Score-select mode** (`select_score` provided, `learner` omitted): selects the best
#'   partial model per transition by `select_score`, reconstructs its learner from
#'   `learner_spec`, and retrains on the full data, passing its scores through. Requires
#'   [fit_partial_models()] to have been run first; takes no `holdout`.
#' @param select_score Character string; mlr3 measure ID (e.g. `"classif.auc"`) used to
#'   rank partial models in score-select mode. Must be `NULL` when `learner` is provided.
#' @param select_maximize Logical; if `TRUE` (default) the model with the highest
#'   `select_score` is selected; if `FALSE`, the lowest. Only used in score-select mode.
#' @export
fit_full_models <- function(
  db,
  learner = NULL,
  select_score = NULL,
  select_maximize = TRUE,
  measures = NULL,
  holdout = c("none", "random", "temporal", "spatial"),
  sample_frac = 0.7,
  block_size = NULL,
  max_train_rows = NULL,
  seed = NULL,
  compute = "default",
  id_trans = NULL,
  id_period_anterior = NULL,
  id_run = 0L
) {
  holdout <- match.arg(holdout)
  measures <- check_fit_args(measures, holdout, sample_frac, block_size, max_train_rows, id_run)
  stopifnot(
    "Provide exactly one of 'learner' or 'select_score'" = xor(
      is.null(learner),
      is.null(select_score)
    ),
    "score-select mode refits partial models without a holdout" = holdout == "none" ||
      is.null(select_score)
  )

  if (!is.null(learner)) {
    coerce_learner_for_classif(learner)
    items <- selected_trans_preds_nested(db, id_trans, id_run)
  } else {
    stopifnot(
      "select_score must be a character string" = is_scalar_character(select_score),
      "select_maximize must be TRUE or FALSE" = is_scalar_logical(select_maximize),
      "trans_models_t is missing" = db$row_count("trans_models_t") > 0L
    )

    # Identify the best partial model per transition (using QUALIFY window function)
    # and get the predictor ID lists from trans_preds_t in the same query. Both are read
    # through the lineage of id_run, so they may come from different ancestors; the full
    # models are labelled with id_run. The partial models may be inherited from an ancestor
    # that allows transitions this run does not, hence the join to the viable transitions.
    items <-
      db$get_query(
        r"[
      with preds_nested as (
        select
          id_trans,
          list(distinct id_pred order by id_pred) as id_pred
        from
          {db$get_read_expr("trans_preds_t", id_run = id_run)}
        where
          is_selected
        group by
          id_trans
      )
      select
        {id_run}::integer as id_run,
        tm.id_trans,
        tm.learner_id,
        pn.id_pred,
        tm.learner_spec,
        tm.learner_params,
        tm.crossval_score,
        tm.crossval_predictions,
      from
        {db$get_read_expr("trans_models_t", id_run = id_run)} tm
      inner join preds_nested pn using (id_trans)
      semi join {viable_trans_read_expr(db, id_trans, id_run)} using (id_trans)
      where
        tm.learner_spec is not null
      qualify row_number() over (
          partition by tm.id_trans
          -- learner_id breaks ties (e.g. two learners scoring an identical AUC), so the
          -- selection does not depend on scan order
          order by tm.crossval_score[{select_score}] {sort_direction},
            tm.learner_id
      ) = 1;
        ]",
        sort_direction = DBI::SQL(if (select_maximize) "desc" else "asc")
      ) |>
      convert_list_cols(
        c("learner_params", "crossval_score"),
        kv_df_to_list
      )
  }

  message(glue::glue("Fitting full models for {nrow(items)} transitions..."))

  items |>
    split(by = c("id_run", "id_trans")) |>
    map_evoland(
      items = _,
      worker_fun = fit_trans_model_worker,
      parent_db = db,
      compute = compute,
      learner = learner,
      measures = measures,
      holdout = holdout,
      sample_frac = sample_frac,
      block_size = block_size,
      max_train_rows = max_train_rows,
      seed = seed,
      refit = TRUE,
      id_period_anterior = id_period_anterior
    ) |>
    data.table::rbindlist() |>
    as_trans_models_t()
}


#' @export
validate.trans_models_t <- function(x, ...) {
  NextMethod()

  # Skip soft checks if empty
  if (nrow(x) == 0L) {
    return(x)
  }

  stopifnot(
    all(x[["id_trans"]] > 0),
    !any(x[["learner_id"]] == "")
  )

  return(x)
}

#' @export
#' @describeIn trans_models_t Print a trans_models_t object as yaml-style list;
#' additional arguments silently ignored
#' @param ... ignored
print.trans_models_t <- function(x, ...) {
  if (nrow(x) > 0) {
    n_trans <- data.table::uniqueN(x[["id_trans"]])
    learner_ids <- unique(x[["learner_id"]])
    n_with_crossval <- sum(!vapply(x[["crossval_predictions"]], is.null, logical(1)))
    n_with_full <- sum(!vapply(x[["learner_full"]], is.null, logical(1)))

    cat(glue::glue(
      "Transition Models Table\n",
      "Total models: {nrow(x)}\n",
      "Transitions: {n_trans}\n",
      "Learners: {paste(learner_ids, collapse = ', ')}\n",
      "With cross-val predictions: {n_with_crossval}, With full models: {n_with_full}\n\n"
    ))
  } else {
    cat("Transition Models Table (empty)\n")
  }
  print_rowwise_yaml(x)
  invisible(x)
}

#' @describeIn trans_models_t Deserialize the cross-validation predictions and return their
#' plots, made with `mlr3viz::autoplot()`, one per model. Requires the `mlr3viz` package.
#' @param db [evoland_db] instance
#' @param id_run Optional integer; filter by run ID.
#' @param id_trans Optional integer; filter by transition ID.
#' @param ... Passed to [mlr3viz::autoplot.PredictionClassif()]
#' @export
crossval_plots <- function(db, id_run = NULL, id_trans = NULL, ...) {
  require_suggested("mlr3viz", "plot cross-validation predictions")

  where_clauses <- c()
  if (!is.null(id_run)) {
    where_clauses <- c(where_clauses, glue::glue("id_run = {id_run}"))
  }
  if (!is.null(id_trans)) {
    where_clauses <- c(where_clauses, glue::glue("id_trans = {id_trans}"))
  }
  where <- if (length(where_clauses) > 0L) paste(where_clauses, collapse = " and ") else NULL

  models <- db$fetch(
    "trans_models_t",
    cols = c("id_run", "id_trans", "learner_id", "crossval_predictions"),
    where = where
  )

  plots <- lapply(seq_len(nrow(models)), function(i) {
    pred_blob <- models$crossval_predictions[[i]]
    if (is.null(pred_blob)) {
      return(NULL)
    }
    prediction <- qs2::qs_deserialize(pred_blob)
    mlr3viz::autoplot(prediction, ...)
  })

  names(plots) <- paste0(
    "id_run=",
    models$id_run,
    "_id_trans=",
    models$id_trans,
    "_",
    models$learner_id
  )

  plots
}
