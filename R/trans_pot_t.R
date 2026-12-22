TRANS_POT_T <- table_spec(
  "trans_pot_t",
  columns = c(
    id_run = "int",
    id_trans = "int",
    id_period_post = "int",
    id_coord = "int",
    value = "float"
  ),
  descriptions = c(
    id_run = "Foreign key to [runs_t]",
    id_trans = "Foreign key to [trans_meta_t]",
    id_period_post = "Foreign key to [periods_t], the posterior period",
    id_coord = "Foreign key to [coords_t]",
    value = "Raw transition potential in \\[0, 1\\], as predicted by the transition's model"
  ),
  key_cols = c("id_run", "id_trans", "id_period_post", "id_coord"),
  partition_cols = "id_run",
  inherit_by = c("id_trans", "id_period_post"),
  allow_extra_cols = FALSE
)

#' Create Transition Potential Table
#'
#' Creates a `trans_pot_t` table, which stores the transition potential of each transition at
#' each coordinate point for a posterior period, `id_period_post`. [predict_trans_pot()]
#' estimates it from the LULC data and predictors of the period before.
#'
#' @name trans_pot_t
#' @aliases trans_pot_t-class
#' @include ducklake_db_utils.R
#'
#' @param x A list or data.frame coercible to a data.table
#'
#' @eval table_spec_rd(TRANS_POT_T)
#' @export
as_trans_pot_t <- function(x) {
  as_table_t(x, TRANS_POT_T)
}

#' @export
validate.trans_pot_t <- function(x, ...) {
  NextMethod()

  # Skip soft checks if empty
  if (nrow(x) == 0L) {
    return(x)
  }

  stopifnot(
    all(x[["value"]] >= 0),
    all(x[["value"]] <= 1)
  )

  return(x)
}

#' @rdname trans_pot_t
#' @details `print()`: Print a trans_pot_t object, passing params to data.table print
#' @param nrow see [data.table::print.data.table]
#' @param ... passed to [data.table::print.data.table]
#' @export
print.trans_pot_t <- function(x, nrow = 10, ...) {
  if (!has_spec_cols(x, TRANS_POT_T)) {
    return(NextMethod())
  }
  if (nrow(x) > 0) {
    n_trans <- data.table::uniqueN(x[["id_trans"]])
    n_periods <- data.table::uniqueN(x[["id_period_post"]])
    n_runs <- data.table::uniqueN(x[["id_run"]])

    cat(glue::glue(
      "Transition Potential Table\n",
      "Rows: {nrow(x)}\n",
      "Transitions: {n_trans}, Periods: {n_periods}, Runs: {n_runs}\n\n"
    ))
  } else {
    cat("Transition Potential Table (empty)\n")
  }
  NextMethod(nrow = nrow, ...)
  invisible(x)
}


#' @rdname trans_pot_t
#' @details `predict_trans_pot()`: For each viable transition in `id_run`, predict the raw
#'   transition potential for a given period and store it in `trans_pot_t` in the database. Raw
#'   potentials are per-transition MLR3 model probabilities; they are **not** yet allocation-ready
#'   (not column-scaled to target rates, not row-closed to max probability of 1). Use
#'   [trans_pot_v()] to obtain allocation-ready values. The predictors of all viable transitions are
#'   read at once, so the neighbor predictors are counted once. Their potentials are committed
#'   together, so an interrupted prediction writes none. With `force = TRUE`, they replace
#'   any potentials the run already holds for the period. The learners have `parallel_predict`
#'   enabled, see [mlr3::Learner]: the prediction task is automatically chunked out to any
#'   [future](https://future.futureverse.org/) workers available.
#' @param db An [evoland_db] instance
#' @param id_period_post scalar integerish, the period to predict for, see [pred_wide_v()]
#' @param select_score character scalar, name of score/measure to identify best fitting model
#' @param select_maximize logical scalar, whether to maximize or minimize `select_score`
#' @param force logical, predict even if `trans_pot_t` already holds potentials for `id_run`
#' and the period (potentials inherited from an ancestor run do not count)
#' @param id_run integer, the run to predict for: its models, predictors and anterior land use are
#' read through its lineage, and the potentials are written under it
#' @return `predict_trans_pot()`: called for side effect; commit `trans_pot_t` to database
#' @export
predict_trans_pot <- function(
  db,
  id_period_post,
  select_score,
  select_maximize,
  force = FALSE,
  id_run = 0L
) {
  stopifnot("id_run must be a single integer" = is_scalar_integerish(id_run))
  viable_trans <- viable_trans_meta(db, id_run = id_run)

  # potentials may come from outside evoland.plus (written to trans_pot_t directly); models are only
  # needed for the transitions left to predict
  to_predict <- viable_trans[["id_trans"]]
  if (!force) {
    # with verbose logging, report the transitions skipped here (pass force = TRUE to recompute)
    to_predict <- setdiff(to_predict, .predicted_trans(db, id_period_post, id_run))
  }
  if (length(to_predict) == 0L) {
    return(invisible(NULL))
  }
  .check_viable_trans_models(db, select_score, to_predict, id_run) # error on missing models
  message(glue::glue("Predicting transition potential for {length(to_predict)} transitions"))

  pred_data_all <- pred_wide_v(db, id_period_post - 1L, id_run = id_run)

  # potentials are collected and committed together, so that an interrupted prediction leaves no
  # partial period behind, and a commit retried on contention does not predict again
  potentials <- list()
  for (id_trans in to_predict) {
    message(glue::glue(
      "Predicting transition {which(to_predict == id_trans)}/",
      "{length(to_predict)} (id_trans={id_trans})"
    ))

    anterior <- viable_trans[
      id_trans == id_sel,
      id_lulc_anterior,
      env = list(id_sel = id_trans)
    ]
    pred_data_post <- pred_data_all[id_lulc_anterior == anterior]

    # Get model for this transition
    model_blob <- db$get_query(
      r"[
      select learner_full
      from {db$get_read_expr("trans_models_t", id_run = id_run)}
      where id_trans = {id_trans}
        and learner_full is not null
      order by crossval_score[{select_score}]::double {sort_direction}, learner_id
      limit 1
      ]",
      sort_direction = DBI::SQL(if (select_maximize) "desc" else "asc"),
      as_atomic = TRUE
    )

    if (length(model_blob) == 0L) {
      warning(glue::glue("No model found for id_trans={id_trans}"))
      next
    }

    learner_obj <- qs2::qs_deserialize(model_blob[[1]])

    if (nrow(pred_data_post) == 0L) {
      warning(glue::glue(
        "No predictor data for id_trans={id_trans}, id_period={id_period_post}"
      ))
      next
    }

    # if future workers are available, chunk out prediction to them
    learner_obj$parallel_predict <- TRUE

    # Predict probabilities; probs keeps the pred_data_post ordering
    probs <- learner_obj$predict_newdata(pred_data_post)$prob[, "TRUE"]

    potentials[[length(potentials) + 1L]] <- data.table::data.table(
      id_run = id_run,
      id_trans = id_trans,
      id_period_post = id_period_post,
      id_coord = pred_data_post$id_coord,
      value = probs
    )
  }

  # replaced, not upserted: rows of cells that have left the anterior class since an earlier
  # prediction would otherwise stay and enter the transition's mean potential
  db$transaction({
    db$delete_from(
      "trans_pot_t",
      where = glue::glue(
        "id_run = {id_run} and id_period_post = {id_period_post} ",
        "and id_trans in ({toString(to_predict)})"
      )
    )
    if (length(potentials)) {
      db$trans_pot_t <- as_trans_pot_t(data.table::rbindlist(potentials))
    }
  })
  invisible(NULL)
}

# called for side effect: error if a viable transition in `id_trans` has no full model with the
# required crossvalidation score
.check_viable_trans_models <- function(self, select_score, id_trans, id_run = 0L) {
  missing_models <- self$get_query(
    r"[
    select id_trans
    from {viable_trans_read_expr(self, id_trans, id_run)}
    anti join (
      from {self$get_read_expr("trans_models_t", id_run = id_run)}
      where
        learner_full is not null
        and crossval_score[{select_score}] is not null
    ) using (id_trans)
    order by id_trans
    ]",
    as_atomic = TRUE
  )

  if (length(missing_models) == 0L) {
    return()
  }

  # If a transition has no valid model but _has_ an error row, print that
  err_messages <-
    self$get_query(
      r"[
        select id_trans, learner_id, learner_params.error_message
        from {self$get_read_expr("trans_models_t", id_run = id_run)}
        where id_trans in ({missing_models*})
          and learner_params.error_message is not null
        ]"
    ) |>
    split(by = c("id_trans", "learner_id"), keep.by = TRUE) |>
    sapply(function(df) {
      glue::glue(
        "id_trans: {df[,id_trans]}, learner_id: {df[,learner_id]}\n",
        df[, error_message],
        "\n",
        .trim = FALSE
      )
    }) |>
    gsub(pattern = "\\x1b\\[[0-9;]*m", replacement = "") # drop color codes

  err_messages <- if (length(err_messages) > 0) {
    c("\nFound following failed models:\n", err_messages)
  } else {
    character()
  }

  stop(
    glue::glue(
      "No fitted model for viable transition(s): {toString(missing_models)}.\n",
      "  Check that trans_models_t has a learner_full with a crossval_score ",
      "'{select_score}' for each viable transition\n",
      .trim = FALSE
    ),
    err_messages
  )
}

# The transitions that already have potentials for the period under id_run itself. Not
# through the lineage: a run with its own models must not take its ancestors' potentials for
# its own. Sharing potentials is explicit, by predicting under the run that shares them (see
# `potentials_ancestor` in allocate_one_period()).
.predicted_trans <- function(self, id_period_post, id_run) {
  if (!"trans_pot_t" %in% self$list_tables()) {
    return(integer(0))
  }

  self$get_query(
    "select distinct id_trans
     from dl_db.trans_pot_t
     where id_run = {id_run} and id_period_post = {id_period_post}",
    as_atomic = TRUE
  )
}
