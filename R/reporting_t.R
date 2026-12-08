REPORTING_T <- table_spec(
  "reporting_t",
  columns = c(key = "char", value = "char"),
  descriptions = c(key = "Unique character key", value = "Value as character"),
  key_cols = "key"
)

#' Create Reporting Table
#'
#' The reporting table holds information handy for writing out reports (tables,
#' graphs...)
#'
#' @name reporting_t
#' @include ducklake_db_utils.R
#'
#' @param x A list or data.frame coercible to a data.table
#' @eval table_spec_rd(REPORTING_T)
#' @export
as_reporting_t <- function(x) {
  as_table_t(x, REPORTING_T)
}

#' @describeIn reporting_t Set or update reporting metadata in the database; called when a
#' database is opened, with the `...` given to `evoland_db$new()`.
#' @param ... Each named argument is entered into the table with the argument name as its key.
#' @param db An [evoland_db] instance
#' @export
set_report <- function(db, ...) {
  params <- list(...)
  if (db$row_count("reporting_t") == 0L) {
    # only upsert if these values are missing upon DB init
    params[["report_name"]] <-
      params[["report_name"]] %||% "evoland_scenario"
    params[["report_name_pretty"]] <-
      params[["report_name_pretty"]] %||% "Default Evoland Scenario"
    params[["report_include_date"]] <-
      params[["report_include_date"]] %||% "TRUE"
    params[["creator_username"]] <-
      params[["creator_username"]] %||% Sys.getenv("USER", unset = "unknown")
  }
  params[["last_opened"]] <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  params[["last_opened_username"]] <- Sys.getenv("USER", unset = "unknown")

  db$reporting_t <- as_reporting_t(list(
    key = names(params), # cannot name a column "key" in data.table()
    value = unlist(params)
  ))
}
