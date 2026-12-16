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
#' @param db An [evoland_db] instance
pred_data_available_v <- function(db) {
  db$get_query(
    read_sql("pred_data_present.sql"),
    pred_data_read_expr = db$get_read_expr("pred_data_t"),
    periods_read_expr = db$get_read_expr("periods_t"),
    pred_meta_read_expr = db$get_read_expr("pred_meta_t"),
    runs_read_expr = db$get_read_expr("runs_t")
  )
}

#' Predictors in Wide Format
#'
#' @description
#' The predictors of transitions in wide format, as the transition models take them: one row
#' per coordinate point and *anterior* period (the period a transition starts from) at which the
#' point holds the anterior class of one of the transitions, and one column per predictor.
#' The models of [trans_models_t] are trained on these rows, with the outcome given by
#' `id_lulc_posterior`, and [predict_trans_pot()] predicts from them.
#'
#' A predictor is read from its data for the anterior period, or, if it has none for that
#' period, from its static data (`id_period = 0`). A point without a value gets the predictor's
#' `fill_value`, see [pred_meta_t]. Neighbor predictors are counted in the LULC data of the
#' anterior period, see [neighbor_predictors].
#'
#' @param db An [evoland_db] instance
#' @param id_period_anterior Integer vector of anterior period IDs, see [periods_t].
#' @param id_trans Integer vector of transition IDs, see [trans_meta_t]. `NA` (default) reads
#'   every viable transition of `id_run`, see [trans_viability_t].
#' @param id_pred Optional integer vector of predictor IDs, see [pred_meta_t]. `NULL`
#'   (default) reads the predictors selected for any of the transitions in [trans_preds_t].
#' @param id_run Integer; the run whose land use, predictors and predictor selection are read,
#'   through its lineage.
#'
#' @return A [data.table::data.table()], ordered by `id_coord` and `id_period_anterior`, so
#'   that subsampling and order-sensitive learners replay:
#'   - `id_coord`: Foreign key to [coords_t]
#'   - `id_period_anterior`: Foreign key to [periods_t]
#'   - `id_lulc_anterior`: The land use class of the point in the anterior period, foreign key
#'     to [lulc_meta_t]
#'   - `id_lulc_posterior`: The land use class of the point in the following period; `NA`
#'     where the run has no land use for it
#'   - `id_pred_<n>`: One column per predictor, in increasing order of `id_pred`, of the type
#'     given in [pred_meta_t]
#' @export
pred_wide_v <- function(db, id_period_anterior, id_trans = NA, id_pred = NULL, id_run = 0L) {
  stopifnot(
    "id_period_anterior must be a non-empty vector of integers" = {
      is_integerish(id_period_anterior) && length(id_period_anterior) > 0L
    },
    "id_trans must be NA or a non-empty vector of integers" = {
      identical(id_trans, NA) || (is_integerish(id_trans) && length(id_trans) > 0L)
    },
    "id_pred must be NULL or a vector of integers" = is.null(id_pred) || is_integerish(id_pred),
    "id_run must be a single integer" = is_scalar_integerish(id_run)
  )

  trans_read_expr <- if (identical(id_trans, NA)) {
    viable_trans_read_expr(db, id_run = id_run)
  } else {
    db$interpolate_sql(
      "(from {db$get_read_expr('trans_meta_t')} where id_trans in ({as.integer(id_trans)*}))"
    )
  }
  # the read expression resolves the lineage before the filter, so a run's deselection wins
  # over an inherited selection
  id_pred <- id_pred %||%
    db$get_query(
      "select distinct id_pred from {db$get_read_expr('trans_preds_t', id_run = id_run)}
       semi join {trans_read_expr} using (id_trans)
       where is_selected",
      as_atomic = TRUE
    )
  pred_meta_t <- db$pred_meta_t
  # a predictor without metadata can be neither cast nor filled
  id_pred <- intersect(sort(unique(as.integer(id_pred))), pred_meta_t[["id_pred"]])
  if (length(id_pred) == 0L) {
    stop("No predictor columns: none of the requested id_pred is in pred_meta_t", call. = FALSE)
  }

  neighbors <- neighbor_pred_meta(pred_meta_t, id_pred)
  # neighbor predictors are counted below: pivoting their empty columns would cost DuckDB about
  # as much memory as the stored predictors
  stored <- setdiff(id_pred, neighbors[["id_pred"]])
  id_period_anterior <- sort(unique(as.integer(id_period_anterior)))
  result <-
    db$get_query(
      read_sql("pred_wide.sql"),
      trans_read_expr = trans_read_expr,
      lulc_data_read_expr = db$get_read_expr("lulc_data_t", id_run = id_run),
      pred_data_read_expr = db$get_read_expr("pred_data_t", id_run = id_run),
      id_period_anterior = id_period_anterior,
      id_period_posterior = id_period_anterior + 1L,
      id_pred = stored,
      pred_cols = paste0("id_pred_", stored, recycle0 = TRUE)
    )
  # without a stored predictor, the pivot's column list is NULL, and so is its column's name
  if (length(stored) == 0L) {
    result[, "NULL" := NULL]
  }

  if (nrow(neighbors) > 0L) {
    cols <- paste0("id_pred_", neighbors[["id_pred"]])
    id_lulc <- sort(unique(result[["id_lulc_anterior"]]))
    for (period in id_period_anterior) {
      counts <- if (identical(id_trans, NA)) {
        # prediction reads every viable transition at once, so nothing would read the counts
        # again; a simulated run would only pile them up, one set per period
        count_neighbors(db, neighbors, period, id_run, id_lulc)
      } else {
        cached_neighbor_counts(db, period, id_run, id_lulc)
      }
      result[
        counts,
        on = c("id_coord", id_period_anterior = "id_period"),
        (cols) := mget(paste0("i.", cols))
      ]
    }
  }

  set_pred_coltypes(result, pred_meta_t)
  pred_cols <- paste0("id_pred_", id_pred)
  data.table::setcolorder(result, c(setdiff(names(result), pred_cols), pred_cols))
  result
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
