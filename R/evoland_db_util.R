#' Utility functions and methods for `evoland_db`
#'
#' Factored out utility functions and methods specifically used in conjunction with
#' `evoland_db` and its subclasses.
#'
#' @name evoland_db_util
#' @keywords internal
NULL

#' @describeIn evoland_db_util Gets the read expression for a given table as one run reads it
#' through its lineage, see `inst/resolved_v.sql`: per slice of the table, the rows of the
#' closest run in the lineage that holds it. Whether a table is run-scoped, and which columns
#' form one slice, is the `inherit_by` of its `table_spec()` in `EVOLAND_SCHEMA`; a table that
#' is not in the registry is run-scoped if its stored metadata carries `inherit_by`. A table
#' that is not run-scoped is read as stored.
#' @param self The `evoland_db` instance
#' @param super The superclass (parent class) environment.
#' @param table_name The name of the table to read from
#' @param id_run Integer, the run whose lineage is read; `NULL` reads every run as stored.
#' @return A SQL expression for a subquery with the columns of the table
get_evoland_db_read_expr <- function(self, super, table_name, id_run) {
  table_read_expr <- super$get_read_expr(table_name)
  if (is.null(id_run)) {
    return(table_read_expr)
  }
  is_registered <- table_name %in% names(EVOLAND_SCHEMA)
  inherit_by <- if (is_registered) {
    EVOLAND_SCHEMA[[table_name]][["inherit_by"]]
  } else {
    self$get_table_metadata(table_name)[["inherit_by"]]
  }
  if (is.null(inherit_by)) {
    return(table_read_expr)
  }
  stopifnot("id_run must be a single integer" = is_scalar_integerish(id_run))

  runs <- assert_runs_exist(self, id_run)
  # a run without ancestors reads its own rows; the base run is read most often
  if (is.na(runs[["parent_id_run"]][runs[["id_run"]] == id_run])) {
    return(self$interpolate_sql("(from {table_read_expr} where id_run = {id_run})"))
  }

  resolved_read_expr <- if (is_registered) {
    super$get_read_expr(lineage_view_name(table_name, "resolved"))
  } else {
    # the views only exist for the tables of the schema
    nearest_read_expr <- self$interpolate_sql("({nearest_sql(self, table_read_expr, inherit_by)})")
    self$interpolate_sql(
      "({resolved_sql(self, table_read_expr, nearest_read_expr, inherit_by)})"
    )
  }
  self$interpolate_sql(
    "(select * exclude (id_run_origin) from {resolved_read_expr} where id_run_origin = {id_run})"
  )
}

# The name of a view that reads a run-scoped table through the lineage: `kind` is "nearest", for
# inst/nearest_v.sql, or "resolved", for inst/resolved_v.sql
lineage_view_name <- function(table_name, kind) {
  sub("_t$", paste0("_", kind, "_v"), table_name)
}

nearest_sql <- function(db, slices_read_expr, inherit_by) {
  db$interpolate_sql(read_sql("nearest_v.sql"))
}

resolved_sql <- function(db, table_read_expr, nearest_read_expr, inherit_by) {
  db$interpolate_sql(read_sql("resolved_v.sql"))
}

# Errors on runs that are not in runs_t, whose lineage a query would silently read as empty;
# returns id_run and parent_id_run of every run
assert_runs_exist <- function(db, id_run) {
  runs <- run_hierarchy(db)
  unknown <- setdiff(id_run, runs[["id_run"]])
  if (length(unknown) > 0L) {
    stop(glue::glue("Runs not in runs_t: {toString(unknown)}"), call. = FALSE)
  }
  invisible(runs)
}

# id_run and parent_id_run of every run; every read through a lineage checks its runs against
# it, so it is read once per change of runs_t
run_hierarchy <- function(db) {
  db$cached(
    "runs_t lineage",
    db$get_query("select id_run, parent_id_run from {db$get_read_expr('runs_t')}"),
    tables = "runs_t"
  )
}

#' Run a worker on each item, in parallel where possible
#'
#' @description
#' Apply a worker function to each item, on mirai daemons when they are set and serially
#' otherwise, and return the results once all items are done. The workflow steps run their
#' work through it; call it directly to run a worker of your own on the database.
#'
#' Turn parallelism on with `mirai::daemons()`, e.g. `mirai::daemons(4)`, and off with
#' `mirai::daemons(0)`; nothing else changes. With daemons set for `compute`, each daemon opens
#' one connection to the same catalog and data files as `parent_db` and reuses it for every
#' item it is given; evoland.plus must be installed where the daemons run. DuckDB on each
#' daemon gets an equal share of its machine's cores, so that the daemons together do not
#' oversubscribe it. Without daemons, the worker gets `parent_db` itself. Workers must not rely
#' on anything but the item and the database: an item carries the run it is for.
#'
#' @param worker_fun A function to apply to each item, with signature `worker_fun(item,
#' db, ...)`.
#' @param items A list of items to iterate over
#' @param parent_db An [evoland_db] instance: passed to the worker in the serial case, and
#' giving the catalog and data path the daemons connect to otherwise, read-only if it is.
#' @param compute Name of the mirai compute profile to run on, see [mirai::daemons()]. The
#' default profile, `"default"`, runs serially while it has no daemons; any other profile
#' must have daemons set. `NULL` always runs serially.
#' @param ... Additional arguments passed to `worker_fun`.
#'
#' @return A list of results
#' @export
map_evoland <- function(
  items,
  worker_fun,
  parent_db,
  compute = "default",
  ...
) {
  stopifnot(
    "compute must be NULL or the name of a mirai compute profile" = is.null(compute) ||
      is_scalar_character(compute)
  )
  serial <- is.null(compute) ||
    (identical(compute, "default") && !mirai::daemons_set(.compute = compute))
  if (serial) {
    return(lapply(X = items, FUN = worker_fun, db = parent_db, ...))
  }
  stopifnot(
    "no mirai daemons are set for this compute profile; see ?mirai::daemons" = {
      mirai::daemons_set(.compute = compute)
    }
  )

  # one connection per daemon, opened once and reused for every item; a daemon already
  # connected to this database from an earlier call keeps its connection. Its DuckDB threads
  # are set on every call, as the number of daemons may have changed.
  mirai::everywhere(
    {
      connected <- exists(".evoland_worker_db", envir = globalenv()) &&
        identical(.evoland_worker_db$catalog, catalog) &&
        identical(.evoland_worker_db$read_only, read_only)
      if (!connected) {
        assign(
          ".evoland_worker_db",
          evoland.plus::evoland_db$new(
            catalog = catalog,
            data_path = data_path,
            read_only = read_only
          ),
          envir = globalenv()
        )
      }
      # DuckDB's default thread count is the number of cores it can use
      .evoland_worker_db$execute("reset threads")
      cores <- .evoland_worker_db$get_query(
        "select current_setting('threads')",
        as_atomic = TRUE
      )
      threads <- max(1L, as.integer(cores) %/% n_daemons)
      .evoland_worker_db$execute(sprintf("set threads to %d", threads))
    },
    catalog = parent_db$catalog,
    data_path = parent_db$data_path,
    read_only = parent_db$read_only,
    n_daemons = mirai::info(.compute = compute)[["connections"]],
    .compute = compute
  )

  mirai::mirai_map(
    items,
    function(item, worker_fun, args) {
      do.call(
        worker_fun,
        c(list(item = item, db = get(".evoland_worker_db", envir = globalenv())), args)
      )
    },
    .args = list(worker_fun = worker_fun, args = list(...)),
    .compute = compute
  )[.stop]
}

# The number of daemons map_evoland() spreads items over on `compute`; 1 when it runs serially
n_evoland_workers <- function(compute = "default") {
  if (is.null(compute) || !mirai::daemons_set(.compute = compute)) {
    return(1L)
  }
  mirai::info(.compute = compute)[["connections"]]
}
