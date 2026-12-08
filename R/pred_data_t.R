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
#' (pred_data_t_float, ...). Neighbor predictors are not stored, see
#' [generate_neighbor_predictors()].
#'
#' @name pred_data_t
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
#' @describeIn pred_data_t Print a pred_data_t object, passing params to data.table print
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

#' @describeIn pred_data_t Check if predictor data is complete, i.e. each entry in
#' [pred_meta_t] is either present in period 0 or for all other periods for a given run.
#' Neighbor predictors are left out: they are computed from `lulc_data_t` where they are
#' used, see [generate_neighbor_predictors()].
pred_data_available_v <- function(self) {
  self$get_query(
    read_sql("pred_data_present.sql"),
    pred_data_read_expr = self$get_read_expr("pred_data_t"),
    periods_read_expr = self$get_read_expr("periods_t"),
    pred_meta_read_expr = self$get_read_expr("pred_meta_t"),
    runs_read_expr = self$get_read_expr("runs_t")
  )
}

#' @describeIn pred_data_t Get transitions along with their predictor data in a wide data.table
#' @param self, [evoland_db] instance to query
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
pred_wide_train_v <- function(
  self,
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

  pred_meta_t <- self$pred_meta_t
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

  cols <- pred_wide_cols(self, id_pred, pred_meta_t)
  result <-
    self$get_query(
      read_sql("pred_wide_train.sql"),
      lulc_data_read_expr = self$get_read_expr("lulc_data_t", id_run = id_run),
      period_read_expr = self$get_read_expr("periods_t"),
      pred_data_read_expr = self$get_read_expr("pred_data_t", id_run = id_run),
      trans_meta_read_expr = self$get_read_expr("trans_meta_t"),
      neighbors_read_expr = cols[["neighbors_read_expr"]],
      id_trans = id_trans,
      id_pred = cols[["id_pred_stored"]],
      id_period_anterior_filter = if (is.null(id_period_anterior)) {
        DBI::SQL("true")
      } else {
        self$interpolate_sql("id_period in ({as.integer(id_period_anterior)*})")
      },
      stored_cols = cols[["stored_cols"]],
      neighbor_cols = cols[["neighbor_cols"]]
    )

  set_pred_coltypes(result, pred_meta_t)
  data.table::setcolorder(
    result,
    c("id_coord", "id_period_anterior", "did_transition", paste0("id_pred_", id_pred))
  )

  result
}

#' @describeIn pred_data_t Get predictor data in a wide data.table for transition potential
#' prediction (cols `id_coord, id_lulc, id_pred_{n}`), for one or several transitions, or for
#' all viable ones if `id_trans` is `NA`. The columns are the union of the transitions'
#' selected predictors, and the rows the coordinates of their anterior classes.
#' @param id_period_anterior Scalar integerish of anterior period ID, i.e. we
#' get the predictors that explain the processes over the next N years
#' @param id_run Integer, the run whose predictors and anterior map are read
pred_wide_predict_v <- function(
  self,
  id_trans,
  id_period_anterior,
  id_run = 0L
) {
  stopifnot(
    "id_trans must be integers or NA" = isTRUE(is.na(id_trans)) || is_integerish(id_trans),
    "id_period_anterior must be a single integer" = is_scalar_integerish(id_period_anterior),
    "id_run must be a single integer" = is_scalar_integerish(id_run)
  )

  if (isTRUE(is.na(id_trans))) {
    # if NA, fetch all data for the run's viable transitions
    trans_condition <- DBI::SQL("is_viable = TRUE")
    trans_filter <- DBI::SQL("")
  } else {
    trans_condition <- self$interpolate_sql("id_trans in ({as.integer(id_trans)*})")
    trans_filter <- self$interpolate_sql("and {trans_condition}")
  }

  # the read expression resolves the lineage before the filter, so a run's deselection wins
  # over an inherited selection. The design matrix needs its columns spelled out, so the
  # selected predictors are passed to inst/pred_wide_predict.sql as a list
  id_pred <- self$get_query(
    "select distinct id_pred from {self$get_read_expr('trans_preds_t', id_run = id_run)}
     where is_selected {trans_filter}
     order by id_pred",
    as_atomic = TRUE
  )
  stopifnot("no predictors in trans_preds_t for the transition(s)" = length(id_pred) > 0L)

  pred_meta_t <- self$pred_meta_t
  cols <- pred_wide_cols(self, id_pred, pred_meta_t)
  result <-
    self$get_query(
      read_sql("pred_wide_predict.sql"),
      # with is_viable resolved for the run, which id_trans = NA filters on
      trans_meta_read_expr = trans_meta_read_expr(self, id_run),
      lulc_data_read_expr = self$get_read_expr("lulc_data_t", id_run = id_run),
      pred_data_read_expr = self$get_read_expr("pred_data_t", id_run = id_run),
      neighbors_read_expr = cols[["neighbors_read_expr"]],
      trans_condition = trans_condition,
      id_period_anterior = id_period_anterior,
      id_pred = cols[["id_pred_stored"]],
      stored_cols = cols[["stored_cols"]],
      neighbor_cols = cols[["neighbor_cols"]]
    )

  set_pred_coltypes(result, pred_meta_t)
  data.table::setcolorder(result, c("id_coord", "id_lulc", paste0("id_pred_", id_pred)))

  result
}

# The neighbor predictors, those with a neighbor_relation in pred_meta_t, with the land use
# class and the distance band each counts
neighbor_pred_meta <- function(pred_meta_t) {
  relation <- pred_meta_t[["neighbor_relation"]]
  is_neighbor <- !vapply(relation, \(r) is.null(r[["id_lulc"]]), logical(1L))
  data.table::data.table(
    id_pred = pred_meta_t[["id_pred"]][is_neighbor],
    id_lulc = vapply(relation[is_neighbor], \(r) as.integer(r[["id_lulc"]]), integer(1L)),
    distance_class = vapply(
      relation[is_neighbor],
      \(r) as.character(r[["distance_class"]]),
      character(1L)
    )
  )
}

# The columns of the design matrices of inst/pred_wide_*.sql, `id_pred_<n>` for each of
# `id_pred`. A stored predictor takes its value from pred_data_t; a neighbor predictor is
# computed from the map instead, by counting the neighbors (n, from neighbors_t) that are of
# its class on the map (m). Stored rows of a neighbor predictor, as written by earlier versions,
# are therefore never read. Each list of columns comes with a leading comma, so that it may be
# empty; without neighbor predictors, neighbors_t is neither required nor read.
pred_wide_cols <- function(self, id_pred, pred_meta_t) {
  neighbors <- neighbor_pred_meta(pred_meta_t)[id_pred %in% ids, env = list(ids = I(id_pred))]
  id_pred_stored <- setdiff(id_pred, neighbors[["id_pred"]])
  stored_cols <- vapply(
    id_pred_stored,
    \(id) {
      self$interpolate_sql(
        "first(value) filter (where id_pred = {id}) as {`col`}",
        col = paste0("id_pred_", id)
      )
    },
    character(1L)
  )
  neighbor_cols <- vapply(
    seq_len(nrow(neighbors)),
    \(i) {
      self$interpolate_sql(
        "count(*) filter (where m.id_lulc = {id_lulc} and n.distance_class = {class}) as {`col`}",
        id_lulc = neighbors[["id_lulc"]][[i]],
        class = neighbors[["distance_class"]][[i]],
        col = paste0("id_pred_", neighbors[["id_pred"]][[i]])
      )
    },
    character(1L)
  )
  list(
    id_pred_stored = id_pred_stored,
    # c("", x) puts the separator in front of the first column too
    stored_cols = glue::glue_sql_collapse(c("", stored_cols), sep = ", "),
    neighbor_cols = glue::glue_sql_collapse(c("", neighbor_cols), sep = ", "),
    neighbors_read_expr = if (nrow(neighbors) > 0L) {
      self$get_read_expr("neighbors_t")
    } else {
      DBI::SQL(
        "(select null::integer as id_coord_origin, null::integer as id_coord_neighbor,
          null::varchar as distance_class where false)"
      )
    }
  )
}

#' @describeIn pred_data_t In-place casting of predictor columns to their
#' correct data types based on pred_meta_t; also fills NA values with fill_value
#' from pred_meta_t if specified
#' @param result data.table with predictor columns named `id_pred_{n}`
#' @param pred_meta_t see [pred_meta_t]
#' @keywords internal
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

#' @describeIn pred_data_t Add a predictor to the database, given a data.table with
#' columns `id_coord`, `id_period`, and `value` (predictor value), under `id_run`.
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
#' `md5sum` field, see [create_pred_meta_t()] and [download_and_verify()]
#' @param unit opt. Character scalar. SI unit for physical properties, or more complex
#' descriptors like "bed nights/year" as a proxy for touristic activity
#' @param id_run Integer; the run the predictor data are written under
add_predictor <- function(
  self,
  private,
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
  self$transaction({
    # a predictor that already exists keeps its id_pred: pred_meta_t is upserted on name,
    # which leaves the id unchanged, so the data must go under that same id
    id_pred <- if ("pred_meta_t" %in% self$list_tables()) {
      self$get_query(
        "select id_pred from dl_db.pred_meta_t where name = {name}",
        as_atomic = TRUE
      )
    }
    if (length(id_pred) == 0L) {
      id_pred <- self$next_id("pred_meta_t", "id_pred")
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
    self$pred_meta_t <- as_pred_meta_t(new_meta_row)

    # copy, so that the caller's table does not gain the id columns
    pred_data_to_add <- data.table::copy(pred_data_raw)
    pred_data_to_add[, id_run := as.integer(id_run)]
    pred_data_to_add[, id_pred := id_pred]
    self$pred_data_t <- as_pred_data_t(pred_data_to_add)
  })
}
