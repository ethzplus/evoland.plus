TRANS_META_T <- table_spec(
  "trans_meta_t",
  columns = c(
    id_trans = "int",
    id_lulc_anterior = "int",
    id_lulc_posterior = "int",
    cardinality = "int",
    frequency_rel = "float",
    frequency_abs = "float"
  ),
  descriptions = c(
    id_trans = "Unique ID for each transition",
    id_lulc_anterior = "Foreign key to [lulc_meta_t], the class before the transition",
    id_lulc_posterior = "Foreign key to [lulc_meta_t], the class after the transition",
    cardinality = "How many times this transition was observed",
    frequency_rel = "Frequency relative to all observed transitions",
    frequency_abs = "Frequency relative to all pairs of consecutive observations, changed or not"
  ),
  key_cols = c("id_lulc_anterior", "id_lulc_posterior"),
  alternate_key_cols = "id_trans"
)

#' Create Transition Metadata Table
#'
#' Creates a trans_meta_t table based on observed land use transitions in the
#' LULC data: one row per observed transition type, with how often it was observed.
#' The table is the same for all runs: `id_trans` identifies a pair of anterior and
#' posterior classes in every run. Whether a transition is viable for modeling is
#' stored per run in [trans_viability_t]; `trans_meta_v(db, id_run)` returns this table
#' with the viability resolved for a run, in a column `is_viable`.
#'
#' The usual workflow derives both tables from the observed transitions:
#'
#' ```r
#' db$trans_meta_t <- derive_trans_meta_t(db)
#' db$trans_viability_t <- derive_trans_viability_t(db, min_cardinality_abs = 5L)
#' ```
#'
#' @name trans_meta_t
#' @include ducklake_db_utils.R
#'
#' @param x A list or data.frame coercible to a trans_meta_t object.
#' @param db An [evoland_db] instance
#'
#' @eval table_spec_rd(TRANS_META_T)
#' @export
as_trans_meta_t <- function(x) {
  as_table_t(x, TRANS_META_T)
}

#' @describeIn trans_meta_t Calculate the transition metadata from the land use transitions
#' of a run (`trans_v(db, id_run)`) in the observed periods. `id_trans` numbers the transitions
#' in the order of their classes.
#' @export
derive_trans_meta_t <- function(db, id_run = 0L) {
  db$get_query(
    r"{
    with trans as (
      from {trans_read_expr(db, id_run)}
      -- a run's lineage also holds the land use it allocated, which is not history
      semi join (from {db$get_read_expr('periods_t')} where not is_extrapolated) using (id_period)
    ),
    counts as (
      select id_lulc_anterior, id_lulc_posterior, count(*) as cardinality
      from trans
      where id_lulc_anterior != id_lulc_posterior
      group by all
    )
    select
      -- in the order of the classes, so that id_trans depends on the observed transitions only
      row_number() over (order by id_lulc_anterior, id_lulc_posterior) as id_trans,
      id_lulc_anterior,
      id_lulc_posterior,
      cardinality,
      cardinality / sum(cardinality) over () as frequency_rel,
      -- relative to every pair of consecutive observations, changed or not
      cardinality / (select count(*) from trans) as frequency_abs
    from counts
    order by id_trans
    }"
  ) |>
    as_trans_meta_t()
}

#' @export
validate.trans_meta_t <- function(x, ...) {
  NextMethod()

  stopifnot(
    all(x[["cardinality"]] >= 0),
    all(x[["frequency_rel"]] >= 0 & x[["frequency_rel"]] <= 1),
    all(x[["frequency_abs"]] >= 0 & x[["frequency_abs"]] <= 1)
  )

  return(x)
}

#' @export
#' @describeIn trans_meta_t Print a trans_meta_t object, passing params to data.table print
#' @param nrow see [data.table::print.data.table]
#' @param ... passed to [data.table::print.data.table]
print.trans_meta_t <- function(x, nrow = 10, ...) {
  if (!has_spec_cols(x, TRANS_META_T)) {
    return(NextMethod())
  }
  if (nrow(x) > 0) {
    cat(glue::glue(
      "Transition Metadata Table\n",
      "Total transition types: {nrow(x)}\n",
      # only as returned by trans_meta_v(db), resolved for a run
      if ("is_viable" %in% names(x)) "Viable for modeling: {sum(x[['is_viable']])}\n" else "",
      "Total observed transitions: {sum(x[['cardinality']])}\n\n"
    ))
  } else {
    cat("Transition Metadata Table (empty)\n")
  }
  NextMethod(nrow = nrow, ...)
  invisible(x)
}

# trans_meta_t with is_viable resolved for `id_run`: the row in trans_viability_t of the
# closest run in the lineage that has one; a transition without any is viable
trans_meta_read_expr <- function(self, id_run) {
  viability_read_expr <- if ("trans_viability_t" %in% self$list_tables()) {
    self$get_read_expr("trans_viability_t", id_run = id_run)
  } else {
    trans_viability_read_expr(self)
  }
  self$interpolate_sql(
    "(select m.*, coalesce(v.is_viable, true) as is_viable
      from {self$get_read_expr('trans_meta_t')} m
      left join {viability_read_expr} v using (id_trans))"
  )
}

#' @describeIn trans_meta_t The transition metadata with `is_viable` resolved for a run,
#' see [trans_viability_t]
#' @export
#' @param id_run Integer, the run whose land use data (`derive_trans_meta_t()`) or viability
#'   overrides (`trans_meta_v()`) are read, through its lineage
trans_meta_v <- function(db, id_run = 0L) {
  stopifnot("id_run must be a single integer" = is_scalar_integerish(id_run))
  db$get_query("from {trans_meta_read_expr(db, id_run)} order by id_trans") |>
    as_trans_meta_t()
}

# Every run's own rows of trans_viability_t, as stored; an empty stand-in before the first
# override
trans_viability_read_expr <- function(db) {
  if ("trans_viability_t" %in% db$list_tables()) {
    return(db$get_read_expr("trans_viability_t"))
  }
  DBI::SQL(
    "(select null::integer as id_run, null::integer as id_trans, null::boolean as is_viable
      where false)"
  )
}

# The viable rows of trans_meta_read_expr(), optionally narrowed to `id_trans`
viable_trans_read_expr <- function(self, id_trans = NULL, id_run = 0L) {
  stopifnot("id_trans must be NULL or integers" = is.null(id_trans) || is_integerish(id_trans))
  trans_clause <- if (is.null(id_trans)) {
    DBI::SQL("")
  } else if (length(id_trans) == 0L) {
    DBI::SQL("and false")
  } else {
    self$interpolate_sql("and id_trans in ({as.integer(id_trans)*})")
  }
  self$interpolate_sql(
    "(from {trans_meta_read_expr(self, id_run)} where is_viable {trans_clause})"
  )
}

# The viable transitions of a run, optionally narrowed to `id_trans`
viable_trans_meta <- function(self, id_trans = NULL, id_run = 0L) {
  self$get_query("from {viable_trans_read_expr(self, id_trans, id_run)} order by id_trans") |>
    as_trans_meta_t()
}
