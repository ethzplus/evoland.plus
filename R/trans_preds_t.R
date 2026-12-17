TRANS_PREDS_T <- table_spec(
  "trans_preds_t",
  columns = c(id_run = "int", id_pred = "int", id_trans = "int", is_selected = "bool"),
  descriptions = c(
    id_run = "Foreign key to [runs_t]",
    id_pred = "Foreign key to [pred_meta_t]",
    id_trans = "Foreign key to [trans_meta_t]",
    is_selected = "Whether the models of the transition use the predictor"
  ),
  key_cols = c("id_run", "id_pred", "id_trans"),
  # each pair is its own slice, so that a run deselects an inherited predictor by holding
  # the pair with is_selected = FALSE
  inherit_by = c("id_pred", "id_trans")
)

#' Create Transition-Predictor Relationship Table
#'
#' Creates a trans_preds_t table, which lists the transition / predictor pairs a run
#' considers. `is_selected` says which of them the transition models use: feature
#' selection sets it to `FALSE` for the predictors it prunes. Further columns, such as the
#' filter scores of [derive_trans_preds_t()], are added to the table as they are written; they
#' are for reporting only. When writing a selection back, assign the scored table with its
#' flags rather than a subset of it: rows left out of the assignment keep the flags they had.
#'
#' @name trans_preds_t
#' @include ducklake_db_utils.R
#'
#' @param db An [evoland_db] instance with populated trans_meta_t and pred_meta_t tables
#' @param x A list or data.frame coercible to a trans_preds_t object. If missing, an
#' empty table will be created. If it has no `is_selected` column, every pair is selected.
#'
#' @eval table_spec_rd(TRANS_PREDS_T)
#' @examples
#' \dontrun{
#' # a typical selection step
#' db$trans_preds_t <- derive_trans_preds_t(db)
#' scores <- derive_trans_preds_t(db, filter = "importance")
#' scores[, is_selected := importance > 100]
#' db$trans_preds_t <- scores
#' }
#' @export
as_trans_preds_t <- function(x) {
  if (!missing(x)) {
    data.table::setDT(x)
    if (!"is_selected" %in% names(x)) {
      x[, is_selected := TRUE]
    }
  }

  as_table_t(x, TRANS_PREDS_T)
}

#' @export
validate.trans_preds_t <- function(x, ...) {
  NextMethod()

  # Skip soft checks if empty
  if (nrow(x) == 0L) {
    return(x)
  }

  stopifnot(
    all(x[["id_pred"]] > 0),
    all(x[["id_trans"]] > 0),
    "is_selected must be TRUE or FALSE, not NA" = !anyNA(x[["is_selected"]])
  )

  return(x)
}

#' @export
#' @describeIn trans_preds_t Print a trans_preds_t object, passing params to data.table print
#' @param nrow see [data.table::print.data.table]
print.trans_preds_t <- function(x, nrow = 10, ...) {
  if (!has_spec_cols(x, TRANS_PREDS_T)) {
    return(NextMethod())
  }
  if (nrow(x) > 0) {
    selected <- x[x[["is_selected"]]]
    n_preds <- data.table::uniqueN(selected[["id_pred"]])
    n_trans <- data.table::uniqueN(selected[["id_trans"]])
    avg_preds_per_trans <- nrow(selected) / n_trans
    avg_trans_per_pred <- nrow(selected) / n_preds

    cat(glue::glue(
      "Transition-Predictor Relationships Table\n",
      "Total relationships: {nrow(x)}, selected: {nrow(selected)}\n",
      "Distinct selected predictors: {n_preds}, distinct transitions: {n_trans}\n",
      "Avg predictors per transition: {round(avg_preds_per_trans, 1)}\n",
      "Avg transitions per predictor: {round(avg_trans_per_pred, 1)}\n\n"
    ))
  } else {
    cat("Transition-Predictor Relationships Table (empty)\n")
  }
  NextMethod(nrow = nrow, ...)
  invisible(x)
}

# The transition-predictor pairs of the viable transitions of a run, optionally narrowed to
# `id_trans`, as a subquery: see inst/viable_trans_preds.sql
viable_trans_preds_read_expr <- function(db, id_trans = NULL, id_run = 0L) {
  stopifnot("id_trans must be NULL or integers" = is.null(id_trans) || is_integerish(id_trans))
  assert_runs_exist(db, id_run)
  db$interpolate_sql(
    read_sql("viable_trans_preds.sql"),
    runs_read_expr = db$get_read_expr("runs_t"),
    trans_meta_read_expr = db$get_read_expr("trans_meta_t"),
    trans_viability_read_expr = trans_viability_read_expr(db),
    trans_preds_read_expr = db$get_read_expr("trans_preds_t"),
    all_trans = is.null(id_trans)
  )
}

# The selected predictors of each viable transition, one row per transition with its id_pred as
# a list, optionally narrowed to `id_trans`. Selection and viability are read through the
# lineage of `id_run`; the rows are labelled with it, as the models fitted from them belong to
# that run.
selected_trans_preds_nested <- function(self, id_trans = NULL, id_run = 0L) {
  self$get_query(
    "select {id_run}::integer as id_run, id_trans,
       list(distinct id_pred order by id_pred) as id_pred
     from {viable_trans_preds_read_expr(self, id_trans, id_run)}
     where is_selected
     group by id_trans
     order by id_trans"
  )
}

# Worker function for parallel mlr3filter::Filter
# Not exported; used internally by derive_trans_preds_t
pred_filter_worker <- function(item, db, filter) {
  stopifnot(inherits(filter, "Filter"), inherits(item, "data.frame"))
  # item has constant id_run and id_trans; extract first value into scalar
  id_run <- item[["id_run"]][1L]
  id_trans <- item[["id_trans"]][1L]
  id_pred <- item[["id_pred"]]
  filter_id <- filter$id

  tryCatch(
    {
      filter_task <- trans_task(db, id_trans = id_trans, id_pred = id_pred, id_run = id_run)

      # this _will_ error if the filter is incompatible with the data. should we
      # hard error?
      filter$calculate(filter_task)

      scores_dt <-
        data.table::as.data.table(filter) |>
        stats::setNames(c("id_pred", filter_id))

      scores_dt[, id_pred := as.integer(sub("^id_pred_", "", id_pred))]
      scores_dt[, id_run := id_run]
      scores_dt[, id_trans := id_trans]
      scores_dt[, is_selected := TRUE]

      return(scores_dt)
    },
    error = function(e) {
      warning(glue::glue("Error processing id_trans={id_trans}: {e$message}"))
      item[[filter_id]] <- NA_real_
      return(item)
    }
  )
}

#' @describeIn trans_preds_t The transition / predictor pairs of a run, for the caller to
#' assign. Without `filter`, every predictor for every transition viable in the run, all
#' selected; assigning it starts or resets a run's selection. With `filter`, the pairs the run
#' selects, scored by an mlr3filters filter: the table gains a column named after the filter's
#' id. Set `is_selected` from the score and assign the table, e.g.
#' `scores[, is_selected := importance > 100]; db$trans_preds_t <- scores`, which also stores
#' the scores. Since only the selected pairs are scored, a second filter refines the selection
#' of the first. A run without any pairs is scored on every pair.
#' @param id_run Integer, the run to derive the pairs for.
#' @param filter `NULL`, an [mlr3filters::Filter] object, or a character string naming a
#' filter for [mlr3filters::flt()]. The filter must be compatible with the feature data
#' types; compare your `pred_meta_t` table to <https://mlr3filters.mlr-org.com>.
#' @param id_trans Optional integer vector of transition IDs; only their pairs are returned.
#' `NULL` (default) returns the pairs of every viable transition.
#' @param compute Name of the mirai compute profile to score on, see [map_evoland()]: on its
#'   daemons when they are set, serially otherwise.
#' @param ... For `derive_trans_preds_t()`, passed to [mlr3filters::flt()] if `filter` is a
#'   string; for `print()`, passed to [data.table::print.data.table]
#' @export
derive_trans_preds_t <- function(
  db,
  id_run = 0L,
  filter = NULL,
  id_trans = NULL,
  compute = "default",
  ...
) {
  stopifnot(
    "id_trans must be NULL or integers" = is.null(id_trans) || is_integerish(id_trans),
    "id_run must be a single integer" = is_scalar_integerish(id_run)
  )
  viable <- viable_trans_meta(db, id_run = id_run)[["id_trans"]]
  full <-
    expand.grid(
      id_run = id_run,
      id_pred = db$pred_meta_t[["id_pred"]],
      id_trans = if (is.null(id_trans)) viable else intersect(viable, id_trans),
      is_selected = TRUE,
      KEEP.OUT.ATTRS = FALSE
    ) |>
    as_trans_preds_t()
  if (is.null(filter)) {
    return(full)
  }
  if (is.character(filter)) {
    filter <- mlr3filters::flt(filter, ...)
  }

  # the scores are for id_run; the pairs may be inherited from an ancestor, so they are
  # labelled with id_run here. Only the key columns: scores of earlier filters are not passed
  # on to the workers. A run's own pairs cover its viable transitions only, but it may
  # inherit the pairs of transitions it disallows from an ancestor, which are skipped
  stored <- if (db$row_count("trans_preds_t") > 0L) {
    db$get_query(
      "select {id_run}::integer as id_run, id_pred, id_trans, is_selected
       from {viable_trans_preds_read_expr(db, id_trans, id_run)}"
    )
  }
  items <-
    (if (NROW(stored) > 0L) stored else full)[is_selected == TRUE] |>
    split(by = "id_trans")

  message(glue::glue("Processing {length(items)} transitions..."))

  map_evoland(
    items = items,
    worker_fun = pred_filter_worker,
    parent_db = db,
    compute = compute,
    filter = filter
  ) |>
    data.table::rbindlist(use.names = TRUE) |>
    as_trans_preds_t()
}
