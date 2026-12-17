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

#' Transition Models Table
#'
#' @description
#' `trans_models_t` holds the models that estimate, for each transition, how likely a cell is
#' to change: per transition and learner, the learner's settings, its scores on held-out rows,
#' and the model trained on every row (`learner_full`) that [predict_trans_pot()] uses.
#'
#' Two functions fit the models, for the caller to assign to `db$trans_models_t`:
#' - `fit_partial_models()` trains a candidate learner for each transition on part of its
#'   rows and scores it on the rows held out (the *holdout*). Call it once per candidate.
#' - `fit_full_models()` trains the models used for prediction, on every row. With
#'   `select_score`, it refits the best-scoring candidate of each transition and keeps its
#'   scores. With `learner`, it fits that learner directly, scoring it first on a `holdout`
#'   if one is given; without, `crossval_score` holds `no.crossval = 1`, so that
#'   [predict_trans_pot()] can still select the model by that score.
#'
#' `as_trans_models_t()` coerces a table to `trans_models_t`.
#' [trans_models_v()] reads the stored models as mlr3 objects, and their scores and
#' predictions as tables.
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
  # the observed periods followed by an observed one; id_period_anterior only narrows them, e.g.
  # to hold out the last observed transition
  observed <- db$periods_t[is_extrapolated == FALSE & id_period > 0L, id_period]
  periods <- intersect(observed[observed < max(observed)], id_period_anterior %||% observed)
  if (length(periods) == 0L) {
    stop(glue::glue("No observed periods to train transition {id_trans} on"), call. = FALSE)
  }
  # a point without land use in the following period has no outcome
  data <- pred_wide_v(db, periods, id_trans, id_pred, id_run)[!is.na(id_lulc_posterior)]
  if (nrow(data) == 0L) {
    stop(glue::glue("No data for transition {id_trans}"), call. = FALSE)
  }
  posterior <- viable_trans_meta(db, id_trans, id_run)[["id_lulc_posterior"]]
  # mlr3 uses factors internally also for twoclass classification
  data[, did_transition := factor(id_lulc_posterior == posterior, levels = c("FALSE", "TRUE"))]
  data[, c("id_lulc_anterior", "id_lulc_posterior") := NULL]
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

# The held-out split of a transition's task as an instantiated mlr3 Resampling, see the
# `holdout` argument of fit_partial_models(). A random holdout is stratified by
# did_transition; a spatial one groups the rows by block instead, as mlr3 cannot stratify
# grouped rows.
holdout_resampling <- function(task, holdout, sample_frac) {
  if (is.numeric(holdout)) {
    periods <- task$backend$data(
      task$row_ids,
      c(task$backend$primary_key, "id_period_anterior")
    )
    is_test <- periods[["id_period_anterior"]] %in% holdout
    if (!any(is_test) || all(is_test)) {
      stop("The holdout periods must split the transitions into training and test rows")
    }
    return(mlr3::rsmp("custom")$instantiate(
      task,
      train_sets = list(periods[[1L]][!is_test]),
      test_sets = list(periods[[1L]][is_test])
    ))
  }
  if (holdout == "random") {
    task$set_col_roles("did_transition", add_to = "stratum")
  } else {
    task$set_col_roles("block", roles = "group")
  }
  mlr3::rsmp("holdout", ratio = sample_frac)$instantiate(task)
}

# Train a fresh clone of `learner` on `row_ids` of `task`. If there are more of them than
# `max_train_rows`, train on a sample instead: every row of the rarer outcome of
# did_transition, up to half of max_train_rows, and a random draw of the other outcome.
# Thinning out one outcome makes a learner predict it as less likely than it is, while
# trans_pot_v() compares the probabilities across transitions. So each sampled row is
# weighted by the number of rows of its outcome it stands for, scaled to a mean weight of 1.
train_trans_learner <- function(learner, task, row_ids, max_train_rows) {
  learner <- learner$clone(deep = TRUE)
  if (is.null(max_train_rows) || length(row_ids) <= max_train_rows) {
    return(learner$train(task, row_ids = row_ids))
  }
  stopifnot("the learner must use weights to train on a sample" = learner$use_weights == "use")

  truth <- task$truth(row_ids)
  n_class <- table(truth)
  rare <- which.min(n_class)
  n_keep <- n_class
  n_keep[rare] <- min(
    n_class[rare],
    max(max_train_rows %/% 2L, max_train_rows - sum(n_class[-rare]))
  )
  n_keep[-rare] <- max_train_rows - n_keep[rare]

  sample <-
    Map(
      \(ids, n, w) data.table::data.table(ids[sample.int(length(ids), n)], rep(w, n)),
      split(row_ids, truth),
      n_keep,
      n_class / n_keep * max_train_rows / length(row_ids)
    ) |>
    data.table::rbindlist() |>
    data.table::setnames(c(task$backend$primary_key, "weight")) |>
    # in the order of pred_wide_v(), for learners that depend on it
    data.table::setorderv(task$backend$primary_key)

  # a copy that shares the task's data, so that the weights stay off the held-out rows
  task <- task$clone(deep = TRUE)$filter(sample[[1L]])
  task$cbind(sample)
  task$set_col_roles("weight", roles = "weights_learner")
  learner$train(task)
}

# Fit one transition's model for fit_partial_models() and fit_full_models(): with a holdout,
# train on the training rows and score on the held-out rows; with `refit`, also train on
# every row for learner_full. Refitting stored partial models, each item carries its learner.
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
  learner <- learner %||% item[["learner"]][[1L]]
  tryCatch(
    {
      task <- trans_task(
        db,
        id_trans = item[["id_trans"]],
        id_pred = item[["id_pred"]][[1L]],
        id_period_anterior = id_period_anterior,
        id_run = item[["id_run"]],
        block_size = if (identical(holdout, "spatial")) block_size
      )
      if (!is.null(seed)) {
        caller_rng <- get_rng_state()
        on.exit(set_rng_state(caller_rng), add = TRUE)
        set.seed(seed)
      }

      trained <- prediction <- NULL
      # predict_trans_pot() selects models by a score, so an unscored one needs a key
      score <- list(no.crossval = 1)
      if (!identical(holdout, "none")) {
        resampling <- holdout_resampling(task, holdout, sample_frac)
        trained <- train_trans_learner(
          learner,
          task,
          resampling$train_set(1L),
          max_train_rows
        )
        # every held-out row is scored, also when the training rows were sampled
        prediction <- trained$predict(task, row_ids = resampling$test_set(1L))
        score <- as.list(prediction$score(measures))
      }
      refitted <- if (refit) train_trans_learner(learner, task, task$row_ids, max_train_rows)

      # for an AutoTuner, the optimal inner learner
      fitted <- trained %||% refitted
      if (inherits(fitted, "AutoTuner")) {
        fitted <- fitted$learner
      }
      params <- c(
        Filter(\(v) is.atomic(v) && length(v) == 1L, fitted$param_set$values),
        # so that a fit on a sample can be told apart, and replayed
        if (!is.null(max_train_rows)) list(max_train_rows = max_train_rows),
        if (!is.null(max_train_rows) && !is.null(seed)) list(train_seed = seed)
      )

      data.table::data.table(
        id_run = item[["id_run"]],
        id_trans = item[["id_trans"]],
        learner_id = fitted$id,
        learner_params = list(if (length(params) > 0L) params),
        learner_spec = list(qs2::qs_serialize(fitted$clone(deep = TRUE)$reset())),
        crossval_score = list(score),
        crossval_predictions = list(if (!is.null(prediction)) qs2::qs_serialize(prediction)),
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
        learner_id = learner$id,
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
    "holdout must be \"none\", \"random\", \"spatial\" or anterior period IDs" = {
      is_integerish(holdout) || isTRUE(holdout %in% c("none", "random", "spatial"))
    },
    "measures must be a non-empty character vector or list of Measure objects" = {
      identical(holdout, "none") ||
        (length(measures) > 0L && all(vapply(measures, inherits, logical(1), "Measure")))
    },
    "sample_frac must be between 0 and 1" = sample_frac > 0 && sample_frac < 1,
    "block_size must be a positive number for a spatial holdout" = {
      !identical(holdout, "spatial") || (is_scalar_numeric(block_size) && block_size > 0)
    },
    "max_train_rows must be NULL or a positive integer" = is.null(max_train_rows) ||
      (is_scalar_integerish(max_train_rows) && max_train_rows > 0)
  )
  measures
}

#' @rdname trans_models_t
#' @param db An [evoland_db] instance
#' @param learner An mlr3 `Learner` or `AutoTuner` object that supports twoclass
#'   classification. Its `predict_type` is coerced to `"prob"` if not already set.
#'   A deep clone is trained for each transition. For an `AutoTuner`, the optimal inner
#'   learner is stored in `learner_spec`. In `fit_full_models()`, omit it to refit the
#'   stored candidates selected by `select_score`.
#' @param measures Either a character vector of mlr3 measure IDs
#'   (e.g. `c("classif.auc", "classif.acc")`) or a list of mlr3 `Measure` objects
#'   (e.g. `list(mlr3::msr("classif.auc"))`), to score the held-out rows. The scores are
#'   stored in `crossval_score`.
#' @param holdout How the rows held out for scoring are chosen. Land use change is clustered
#'   in space and time, so rows held out at random have neighbors in space or time among the
#'   training rows, and their scores tend to be optimistic about predicting other places or
#'   periods.
#'   - `"random"`: a random share of the rows, stratified by `did_transition`. The default of
#'     `fit_partial_models()`.
#'   - `"spatial"`: random square blocks of side `block_size`; the rows of a block are either
#'     all trained on or all held out. Not stratified, so the held-out rows may lack
#'     transitions when they are rare and the blocks few.
#'   - Integer anterior period IDs: the transitions from these periods are held out, the
#'     others trained on; e.g. the latest period, to score how well a model predicts a later
#'     period.
#'   - `"none"`: no holdout and no scores. The default of `fit_full_models()`.
#' @param sample_frac Numeric between 0 and 1, the share of the rows, or of the blocks, that a
#'   random or spatial holdout trains on. Default 0.7.
#' @param block_size Numeric, the side of the blocks of a spatial holdout, in the unit of the
#'   CRS of [coords_t].
#' @param max_train_rows Optional integer, the largest number of rows a learner is trained
#'   on, to keep fitting fast on large domains. `NULL` (default) trains on every row. A
#'   transition with more rows is trained on a random sample: it keeps the rows of the rarer
#'   outcome (usually the cells that changed), up to half of `max_train_rows`, and thins out
#'   the common one. The sampled rows are weighted so that the predicted probabilities stay
#'   comparable to those of a fit on every row, which needs a learner that supports weights.
#'   Rows held out for scoring are never sampled.
#' @param seed Optional integer seed, set before each transition's fit, so that the holdout,
#'   the sample of `max_train_rows` and a learner drawing random numbers replay.
#' @param compute Name of the mirai compute profile to run on, see [map_evoland()]: on its
#'   daemons when they are set, serially otherwise.
#' @param id_trans Optional integer vector of transition IDs; only these transitions are
#'   fitted. `NULL` (default) fits every viable transition.
#' @param id_period_anterior Optional integer vector of anterior period IDs; only the
#'   transitions from these periods are trained on or held out, e.g. to leave out the latest
#'   period for a backcast. `NULL` (default) uses every observed period.
#' @param id_run Integer; the run to fit for. Its predictor selection is read through its
#'   lineage, and the models are labelled with it.
#' @export
fit_partial_models <- function(
  db,
  learner,
  measures,
  holdout = "random",
  sample_frac = 0.7,
  block_size = NULL,
  max_train_rows = NULL,
  seed = NULL,
  compute = "default",
  id_trans = NULL,
  id_period_anterior = NULL,
  id_run = 0L
) {
  measures <- check_fit_args(measures, holdout, sample_frac, block_size, max_train_rows, id_run)
  viable_trans <- selected_trans_preds_nested(db, id_trans, id_run)
  coerce_learner_for_classif(learner)
  stopifnot(
    "fit_partial_models() needs a holdout" = !identical(holdout, "none"),
    "No viable transitions" = nrow(viable_trans) > 0L
  )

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

#' @rdname trans_models_t
#' @param select_score Character string; mlr3 measure ID (e.g. `"classif.auc"`) by which the
#'   best candidate of each transition is selected for refitting. Only without `learner`.
#' @param select_maximize Logical; if `TRUE` (default) the candidate with the highest
#'   `select_score` is selected; if `FALSE`, the lowest.
#' @export
fit_full_models <- function(
  db,
  learner = NULL,
  select_score = NULL,
  select_maximize = TRUE,
  measures = NULL,
  holdout = "none",
  sample_frac = 0.7,
  block_size = NULL,
  max_train_rows = NULL,
  seed = NULL,
  compute = "default",
  id_trans = NULL,
  id_period_anterior = NULL,
  id_run = 0L
) {
  measures <- check_fit_args(measures, holdout, sample_frac, block_size, max_train_rows, id_run)
  stopifnot(
    "Provide exactly one of 'learner' or 'select_score'" = xor(
      is.null(learner),
      is.null(select_score)
    ),
    "refitting the selected candidates takes no holdout" = identical(holdout, "none") ||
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
    # the best candidate per transition, through the lineage of id_run; learner_id breaks
    # ties, so that the selection does not depend on scan order
    candidates <-
      db$get_query(
        "select id_trans, learner_spec, crossval_score, crossval_predictions
         from {db$get_read_expr('trans_models_t', id_run = id_run)}
         where learner_spec is not null
         qualify row_number() over (
           partition by id_trans
           order by crossval_score[{select_score}] {sort_direction}, learner_id
         ) = 1",
        sort_direction = DBI::SQL(if (select_maximize) "desc" else "asc")
      ) |>
      convert_list_cols("crossval_score", kv_df_to_list)
    items <- selected_trans_preds_nested(db, id_trans, id_run)[
      candidates,
      on = "id_trans",
      nomatch = NULL
    ][,
      learner := lapply(learner_spec, qs2::qs_deserialize)
    ]
  }

  message(glue::glue("Fitting full models for {nrow(items)} transitions..."))

  models <-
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
    data.table::rbindlist()

  if (!is.null(select_score)) {
    # a refitted candidate keeps its scores
    models[
      candidates,
      on = "id_trans",
      `:=`(crossval_score = i.crossval_score, crossval_predictions = i.crossval_predictions)
    ]
  }
  as_trans_models_t(models)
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
  if (!has_spec_cols(x, TRANS_MODELS_T)) {
    return(NextMethod())
  }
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

# trans_models_t as stored, optionally narrowed to the models of `id_run` and `id_trans`
trans_models_read_expr <- function(db, id_run, id_trans) {
  stopifnot(
    "id_run must be NULL or integers" = is.null(id_run) || is_integerish(id_run),
    "id_trans must be NULL or integers" = is.null(id_trans) || is_integerish(id_trans)
  )
  in_ids <- function(col, ids) {
    if (is.null(ids)) DBI::SQL("true") else db$interpolate_sql("{`col`} in ({as.integer(ids)*})")
  }
  db$interpolate_sql(
    "(from {db$get_read_expr('trans_models_t')}
      where {in_ids('id_run', id_run)} and {in_ids('id_trans', id_trans)})"
  )
}

# The runs that use each stored model: those whose read of trans_models_t through their
# lineage returns it, as the model's run is the closest in their lineage with models of its
# transition
trans_model_users <- function(db) {
  runs <- db$runs_t
  present <- db$get_query(
    "select distinct id_run, id_trans from {db$get_read_expr('trans_models_t')}"
  )
  lineages <- data.table::rbindlist(lapply(runs[["id_run"]], \(user) {
    lineage <- get_lineage(runs, user)
    data.table::data.table(id_run_user = user, id_run = lineage, depth = seq_along(lineage))
  }))
  unique(
    present[lineages, on = "id_run", nomatch = NULL, allow.cartesian = TRUE][order(depth)],
    by = c("id_run_user", "id_trans")
  )[
    order(id_run_user),
    .(id_run_users = list(id_run_user)),
    by = .(id_run, id_trans)
  ]
}

#' Transition Models and Their Cross-Validation Results
#'
#' @description
#' Read the models in [trans_models_t] in a form ready for analysis and plotting, e.g. with
#' [mlr3viz](https://mlr3viz.mlr-org.com/). Each reads the models as stored, each model
#' once, with `id_run` the run it was fitted for.
#'
#' - `trans_models_v()` returns the rows of [trans_models_t] with the mlr3 objects
#'   deserialized: `learner_spec` and `learner_full` hold `Learner` objects,
#'   `crossval_predictions` `PredictionClassif` objects, and each is `NULL` where a row
#'   holds none. Deserializing every trained model in `learner_full` can take much memory;
#'   leave it out of `cols` where it is not needed. Without `cols`, `id_run_users` lists
#'   the runs that use each model: a run uses the models of a transition from the closest
#'   run in its lineage that has any, as [predict_trans_pot()] does.
#' - `crossval_scores_v()` returns the cross-validation scores, one row per run, transition,
#'   learner and measure. A failed fit has one row, with `measure` and `score` `NA`. A model
#'   fitted without a holdout has a single row with `measure` `"no.crossval"` and `score` 1,
#'   see [fit_full_models()].
#' - `crossval_predictions_v()` returns the predictions on the held-out rows of every model
#'   that has them, bound into one table. `row_ids` are the row IDs of the mlr3 task the model
#'   was fitted on; they do not identify a coordinate point or period on their own.
#'
#' @param db An [evoland_db] instance
#' @param id_run Optional integer vector of run IDs; only the models fitted for these runs are
#'   read. `NULL` (default) reads the models of every run.
#' @param id_trans Optional integer vector of transition IDs; only their models are read.
#'   `NULL` (default) reads every transition.
#' @param cols Optional character vector of the columns of [trans_models_t] to return.
#'   `NULL` (default) returns all of them.
#'
#' @return A [data.table::data.table()]:
#' - `trans_models_v()`: the columns of [trans_models_t] and `id_run_users`, an integer
#'   vector of run IDs per model; or only the columns named in `cols`.
#' - `crossval_scores_v()`: `id_run`, `id_trans`, `id_lulc_anterior`, `id_lulc_posterior`,
#'   `learner_id`, `measure` and `score`.
#' - `crossval_predictions_v()`: `id_run`, `id_trans` and `learner_id`, followed by the
#'   columns of `data.table::as.data.table()` on a `PredictionClassif`: `row_ids`, `truth`,
#'   `response`, `prob.FALSE` and `prob.TRUE`.
#'
#' @examples
#' \dontrun{
#' predictions <- trans_models_v(db, id_trans = 1L)[["crossval_predictions"]]
#' predictions[[1L]]$score(mlr3::msr("classif.logloss"))
#' # with mlr3viz installed, a ROC curve: mlr3viz::autoplot(predictions[[1L]], type = "roc")
#' }
#' @export
trans_models_v <- function(db, id_run = NULL, id_trans = NULL, cols = NULL) {
  models <- db$get_query(
    "select {sel}
     from {trans_models_read_expr(db, id_run, id_trans)}
     order by id_run, id_trans, learner_id",
    sel = if (is.null(cols)) DBI::SQL("*") else db$interpolate_sql("{`cols`*}")
  )
  convert_list_cols(
    models,
    intersect(c("learner_params", "crossval_score"), names(models)),
    kv_df_to_list
  )
  convert_list_cols(
    models,
    intersect(c("learner_spec", "crossval_predictions", "learner_full"), names(models)),
    \(blob) if (!is.null(blob)) qs2::qs_deserialize(blob)
  )
  if (is.null(cols)) {
    models[trans_model_users(db), on = c("id_run", "id_trans"), id_run_users := i.id_run_users]
  }
  models
}

#' @rdname trans_models_v
#' @export
crossval_scores_v <- function(db, id_run = NULL, id_trans = NULL) {
  # a failed fit has an empty map, which the left join keeps as a row without a measure
  db$get_query(
    r"{
    select
      m.id_run,
      m.id_trans,
      t.id_lulc_anterior,
      t.id_lulc_posterior,
      m.learner_id,
      s.entry.key as measure,
      s.entry.value::double as score
    from
      {trans_models_read_expr(db, id_run, id_trans)} m
      join {db$get_read_expr('trans_meta_t')} t using (id_trans)
      left join lateral unnest(map_entries(m.crossval_score)) as s (entry) on true
    order by
      m.id_run,
      m.id_trans,
      m.learner_id,
      measure
    }"
  )
}

#' @rdname trans_models_v
#' @export
crossval_predictions_v <- function(db, id_run = NULL, id_trans = NULL) {
  trans_models_v(
    db,
    id_run,
    id_trans,
    cols = c("id_run", "id_trans", "learner_id", "crossval_predictions")
  )[,
    # per group a single model, or none: a model without predictions adds no rows
    data.table::rbindlist(lapply(crossval_predictions, data.table::as.data.table)),
    by = .(id_run, id_trans, learner_id)
  ]
}
