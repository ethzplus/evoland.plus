PRED_DATA_T <- table_spec(
  "pred_data_t",
  columns = c(
    id_run = "int",
    id_period = "int",
    id_pred = "int",
    id_coord = "int",
    value = "float"
  ),
  descriptions = c(
    id_run = "Foreign key to [runs_t]",
    id_period = "Foreign key to [periods_t]",
    id_pred = "Foreign key to [pred_meta_t]",
    id_coord = "Foreign key to [coords_t]",
    value = "Predictor value, stored as double and cast back through [pred_meta_t]"
  ),
  key_cols = c("id_run", "id_period", "id_pred", "id_coord"),
  partition_cols = c("id_run", "id_period"),
  inherit_by = c("id_period", "id_pred"),
  allow_extra_cols = FALSE
)

#' Create Predictor Data Table
#'
#' Construct and validate a `pred_data_t` objects, which are used to store predictor
#' data. Different data types (float, int, bool) have different subclasses
#' (pred_data_t_float, ...). Neighbor predictors are not stored, see [neighbor_predictors].
#'
#' @name pred_data_t
#' @aliases pred_data_t-class
#' @include ducklake_db_utils.R
#'
#' @param x Coercible to data.table
#'
#' @eval table_spec_rd(PRED_DATA_T)
#' @export
as_pred_data_t <- function(x) {
  as_table_t(x, PRED_DATA_T)
}

#' @export
#' @rdname pred_data_t
#' @details `print()`: Print a pred_data_t object, passing params to data.table print
#' @param nrow see [data.table::print.data.table]
#' @param ... passed to [data.table::print.data.table]
print.pred_data_t <- function(x, nrow = 10, ...) {
  if (nrow(x) > 0) {
    n_runs <- data.table::uniqueN(x[["id_run"]])
    n_periods <- data.table::uniqueN(x[["id_period"]])
    n_preds <- data.table::uniqueN(x[["id_pred"]])
    n_coords <- data.table::uniqueN(x[["id_coord"]])

    cat(glue::glue(
      "Raw Predictor Data Table (values as floats)\n",
      "Recover original values through [pred_meta_t]\n",
      "Observations: {nrow(x)}\n",
      "Runs: {n_runs}, Periods: {n_periods}, Predictors: {n_preds}, Coordinates: {n_coords}\n\n"
    ))
  } else {
    cat(glue::glue("Raw Predictor Data Table (empty)\n"))
  }
  NextMethod(nrow = nrow, ...)
  invisible(x)
}

#' @rdname pred_data_t
#' @details `pred_data_available_v()`: A diagnostic: check if predictor data is complete, i.e.
#'   each entry in [pred_meta_t] is either present in period 0 or for all other periods for a
#'   given run. Neighbor predictors are left out, see [neighbor_predictors].
#' @export
pred_data_available_v <- function(db) {
  db$get_query(
    read_sql("pred_data_present.sql"),
    pred_data_read_expr = db$get_read_expr("pred_data_t"),
    periods_read_expr = db$get_read_expr("periods_t"),
    pred_meta_read_expr = db$get_read_expr("pred_meta_t"),
    runs_read_expr = db$get_read_expr("runs_t")
  )
}

#' @rdname pred_data_t
#' @details `pred_wide_train_v()`: Get transitions along with their predictor data in a wide
#'   data.table
#' @param db An [evoland_db] instance
#' @param id_trans Integer transition ID, see [trans_meta_t]
#' @param id_pred Optional integer vector of predictor IDs to include; if
#'        missing, use all predictor IDs from [pred_meta_t]
#' @param id_period_anterior Optional integer vector of anterior period IDs to train on,
#'        e.g. to hold out the last observed transition for validation; if `NULL`
#'        (default), every observed anterior period is used
#' @param id_run Integer, the run whose land use and predictors are read, through its lineage
#' @return data.table with columns id_coord, id_period, did_transition (bool),
#'         and one column per predictor (`id_pred_{n}`), ordered by id_coord and
#'         id_period_anterior so that subsampling and order-sensitive learners replay
#' @export
pred_wide_train_v <- function(
  db,
  id_trans,
  id_pred,
  id_period_anterior = NULL,
  id_run = 0L
) {
  stopifnot(
    "id_trans must be a single integer" = is_scalar_integerish(id_trans),
    "id_run must be a single integer" = is_scalar_integerish(id_run),
    "id_period_anterior must be integerish or NULL" = {
      is.null(id_period_anterior) || is_integerish(id_period_anterior)
    },
    "id_period_anterior must not be empty" = {
      is.null(id_period_anterior) || length(id_period_anterior) > 0L
    },
    "id_pred must be missing or a vector of integers" = missing(id_pred) || is_integerish(id_pred)
  )

  pred_meta_t <- db$pred_meta_t
  if (missing(id_pred)) {
    id_pred <- pred_meta_t[["id_pred"]]
  } else {
    # a predictor without metadata cannot be cast or filled; with the pivot's columns
    # spelled out (see inst/pred_wide_train.sql), it would otherwise come back as NULLs
    id_pred <- intersect(sort(unique(as.integer(id_pred))), pred_meta_t[["id_pred"]])
    if (length(id_pred) == 0L) {
      stop("No predictor columns: none of the requested id_pred is in pred_meta_t", call. = FALSE)
    }
  }

  neighbors <- neighbor_pred_meta(pred_meta_t, id_pred)
  # neighbor predictors are counted below: pivoting their empty columns would cost DuckDB about
  # as much memory as the stored predictors
  stored <- setdiff(id_pred, neighbors[["id_pred"]])
  result <-
    db$get_query(
      read_sql("pred_wide_train.sql"),
      lulc_data_read_expr = db$get_read_expr("lulc_data_t", id_run = id_run),
      period_read_expr = db$get_read_expr("periods_t"),
      pred_data_read_expr = db$get_read_expr("pred_data_t", id_run = id_run),
      trans_meta_read_expr = db$get_read_expr("trans_meta_t"),
      id_trans = id_trans,
      id_pred = stored,
      id_period_anterior_filter = if (is.null(id_period_anterior)) {
        DBI::SQL("true")
      } else {
        db$interpolate_sql("id_period in ({as.integer(id_period_anterior)*})")
      },
      pred_cols = paste0("id_pred_", stored, recycle0 = TRUE)
    )

  if (nrow(neighbors) > 0L) {
    cols <- paste0("id_pred_", neighbors[["id_pred"]])
    for (period in unique(result[["id_period_anterior"]])) {
      result[
        cached_neighbor_counts(db, period, id_run),
        on = c("id_coord", id_period_anterior = "id_period"),
        (cols) := mget(paste0("i.", cols))
      ]
    }
  }
  finish_pred_wide(result, pred_meta_t, id_pred, stored)
  result
}

#' @rdname pred_data_t
#' @details `pred_wide_predict_v()`: Get predictor data in a wide data.table for transition
#'   potential prediction (cols `id_coord, id_pred_{n}`)
#' @param id_period_anterior Scalar integerish of anterior period ID, i.e. we
#' get the predictors that explain the processes over the next N years
#' @param id_run Integer, the run whose predictors and anterior land use are read
#' @export
pred_wide_predict_v <- function(
  db,
  id_trans,
  id_period_anterior,
  id_run = 0L
) {
  stopifnot(
    "id_trans must be a single integer or NA" = is.na(id_trans) || is_scalar_integerish(id_trans),
    "id_period_anterior must be a single integer" = is_scalar_integerish(id_period_anterior),
    "id_run must be a single integer" = is_scalar_integerish(id_run)
  )

  if (is.na(id_trans)) {
    # if NA, fetch all data for the run's viable transitions. used for prefetch.
    trans_condition <- DBI::SQL("is_viable = TRUE")
    trans_filter <- DBI::SQL("")
  } else {
    # only fetch data for single transition
    trans_condition <- db$interpolate_sql("id_trans = {id_trans}")
    trans_filter <- db$interpolate_sql("and {trans_condition}")
  }

  # the read expression resolves the lineage before the filter, so a run's deselection wins
  # over an inherited selection. The pivot needs its columns spelled out, so the selected
  # predictors are passed to inst/pred_wide_predict.sql as a list
  id_pred <- db$get_query(
    "select distinct id_pred from {db$get_read_expr('trans_preds_t', id_run = id_run)}
     where is_selected {trans_filter}
     order by id_pred",
    as_atomic = TRUE
  )
  stopifnot("no predictors in trans_preds_t for the transition(s)" = length(id_pred) > 0L)

  pred_meta_t <- db$pred_meta_t
  neighbors <- neighbor_pred_meta(pred_meta_t, id_pred)
  # neighbor predictors are counted below, see pred_wide_train_v()
  stored <- setdiff(id_pred, neighbors[["id_pred"]])
  result <-
    db$get_query(
      read_sql("pred_wide_predict.sql"),
      # with is_viable resolved for the run, which the prefetch (id_trans = NA) filters on
      trans_meta_read_expr = trans_meta_read_expr(db, id_run),
      lulc_data_read_expr = db$get_read_expr("lulc_data_t", id_run = id_run),
      pred_data_read_expr = db$get_read_expr("pred_data_t", id_run = id_run),
      trans_condition = trans_condition,
      id_period_anterior = id_period_anterior,
      id_pred = stored,
      pred_cols = paste0("id_pred_", stored, recycle0 = TRUE)
    )

  if (nrow(neighbors) > 0L) {
    cols <- paste0("id_pred_", neighbors[["id_pred"]])
    result[
      count_neighbors(db, neighbors, id_period_anterior, id_run, result[["id_coord"]]),
      on = "id_coord",
      (cols) := mget(paste0("i.", cols))
    ]
  }
  finish_pred_wide(result, pred_meta_t, id_pred, stored)
  result
}

# Cast and fill the predictor columns of a design matrix, and order them by id_pred, by
# reference
finish_pred_wide <- function(result, pred_meta_t, id_pred, stored) {
  # without a stored predictor, the pivot's column list is NULL, and so is its column's name
  if (length(stored) == 0L) {
    result[, "NULL" := NULL]
  }
  set_pred_coltypes(result, pred_meta_t)
  pred_cols <- paste0("id_pred_", id_pred)
  data.table::setcolorder(result, c(setdiff(names(result), pred_cols), pred_cols))
}

#' @rdname pred_data_t
#' @details `set_pred_coltypes()`: In-place casting of predictor columns to their correct data types
#'   based on pred_meta_t; also fills NA values with fill_value from pred_meta_t if specified
#' @param result data.table with predictor columns named `id_pred_{n}`
#' @param pred_meta_t see [pred_meta_t]
#' @noRd
set_pred_coltypes <- function(result, pred_meta_t) {
  # look up data type for each predictor and cast accordingly; also convert factors to R
  # factors with correct levels
  for (col in grep("^id_pred_", names(result), value = TRUE)) {
    meta_row <- pred_meta_t[paste0("id_pred_", id_pred) == col]
    if (nrow(meta_row) != 1L) {
      # should never happen, but just in case
      next
    }
    cast_type <- dtype <- as.character(meta_row$data_type)

    # manually reconstructing factors: cast to int, then add attrs
    cast_type <- ifelse(dtype %in% c("factor", "ordered"), "int", cast_type)

    cast_dt_col(result, col, cast_type)
    if (dtype == "factor") {
      lvls <- meta_row$factor_levels[[1L]]
      data.table::setattr(result[[col]], "levels", lvls)
      data.table::setattr(result[[col]], "class", "factor")
    } else if (dtype == "ordered") {
      lvls <- meta_row$factor_levels[[1L]]
      data.table::setattr(result[[col]], "levels", lvls)
      data.table::setattr(result[[col]], "class", c("ordered", "factor"))
    }

    # if col is factor, fill_value being a character is safe
    # dt set() can add a new level if it's not already present
    fill_value <- meta_row$fill_value |> utils::type.convert(as.is = TRUE)
    if (!is.na(fill_value)) {
      data.table::set(
        result,
        i = which(is.na(result[[col]])),
        j = col,
        value = fill_value
      )
    }
  }
}

#' @rdname pred_data_t
#' @details `add_predictor()`: Add a predictor to the database, given a data.table with columns
#'   `id_coord`, `id_period`, and `value` (predictor value), under `id_run`.
#' @param pred_data_raw data.table with columns id_coord, id_period, and value
#' (predictor value); the data type of the value is stored in [pred_meta_t]
#' @param name Character scalar, unique name of predictor. If already present in
#' `pred_meta_t`, the predictor keeps its `id_pred`: its metadata is updated, and its data
#' is upserted, so values at coordinates and periods not in `pred_data_raw` remain.
#' @param fill_value Value to use for coordinates registered in [coords_t] but not in
#' the provided `pred_data_raw`. e.g. where no known population is registered,
#' assume pop. 0. For a factor variable, this could be a base case, e.g. for
#' different nature reserve types, this could be the "not in a reserve" type.
#' @param pretty_name opt. Character scalar, friendly name for plots/output
#' @param description opt. Character scalar. Long description / operationalisation
#' @param orig_format opt. Character scalar. Original format description
#' @param sources opt. list of lists: each list containing one `url` and a
#' `md5sum` field, see [as_pred_meta_t()] and [download_and_verify()]
#' @param unit opt. Character scalar. SI unit for physical properties, or more complex
#' descriptors like "bed nights/year" as a proxy for touristic activity
#' @param id_run Integer; the run the predictor data are written under
#' @export
add_predictor <- function(
  db,
  pred_data_raw,
  name,
  fill_value,
  pretty_name = name,
  description = NA_character_,
  orig_format = NA_character_,
  sources = list(),
  unit = NA_character_,
  id_run = 0L
) {
  stopifnot("id_run must be a single integer" = is_scalar_integerish(id_run))
  # one transaction: the id_pred is looked up or allocated against what pred_meta_t holds,
  # and a failure between the two upserts would leave a predictor with no data
  invisible(db$transaction({
    # a predictor that already exists keeps its id_pred: pred_meta_t is upserted on name,
    # which leaves the id unchanged, so the data must go under that same id
    id_pred <- if ("pred_meta_t" %in% db$list_tables()) {
      db$get_query(
        "select id_pred from dl_db.pred_meta_t where name = {name}",
        as_atomic = TRUE
      )
    }
    if (length(id_pred) == 0L) {
      id_pred <- db$next_id("pred_meta_t", "id_pred")
    }

    new_meta_row <- data.table::data.table(
      id_pred = id_pred,
      name = name,
      pretty_name = pretty_name,
      description = description,
      orig_format = orig_format,
      sources = list(sources),
      unit = unit,
      data_type = switch(
        class(pred_data_raw[["value"]])[[1]],
        integer = "int",
        numeric = "float",
        logical = "bool",
        factor = "factor",
        ordered = "ordered",
        stop("Unsupported data type for value column")
      ),
      fill_value = fill_value,
      factor_levels = {
        if (is.factor(pred_data_raw[["value"]])) {
          list(levels(pred_data_raw[["value"]]))
        } else {
          list(character(0))
        }
      }
    )

    # upsert
    db$pred_meta_t <- as_pred_meta_t(new_meta_row)

    # copy, so that the caller's table does not gain the id columns
    pred_data_to_add <- data.table::copy(pred_data_raw)
    pred_data_to_add[, id_run := as.integer(id_run)]
    pred_data_to_add[, id_pred := id_pred]
    db$pred_data_t <- as_pred_data_t(pred_data_to_add)
  }))
}
