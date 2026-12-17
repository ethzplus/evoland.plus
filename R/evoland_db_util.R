#' Utility functions and methods for `evoland_db`
#'
#' Factored out utility functions and methods specifically used in conjunction with
#' `evoland_db` and its subclasses.
#'
#' @name evoland_db_util
#' @keywords internal
NULL

#' @describeIn evoland_db_util Gets the read expression for a given table, taking into
#' account the run lineage. Whether a table is run-scoped, and which columns form one
#' inheritance slice, is the `inherit_by` of its `table_spec()` in `EVOLAND_SCHEMA`; a table
#' that is not in the registry is run-scoped if its stored metadata carries `inherit_by`.
#' A table that is not run-scoped, or a read without `id_run`, falls back to the default
#' read expression. Otherwise, the read expression filters for `id_run` and its lineage,
#' taking each slice from the closest run in the lineage that holds it.
#' @param self The `evoland_db` instance
#' @param super The superclass (parent class) environment.
#' @param table_name The name of the table to read from
#' @param id_run Integer, the run whose lineage is read; `NULL` reads every run as stored. For
#'   `lineage_read_expr()`, a vector of runs.
#' @return A SQL expression string to read most specific data for slice
get_evoland_db_read_expr <- function(self, super, table_name, id_run) {
  base_read_expr <- super$get_read_expr(table_name)
  if (is.null(id_run)) {
    return(base_read_expr)
  }

  inherit_by <- inherit_by_cols(self, table_name)
  if (is.null(inherit_by)) {
    return(base_read_expr)
  }

  distinctness_cols <- c("id_run", inherit_by)

  run_lineage <- get_lineage(run_hierarchy(self), as.integer(id_run))

  # Single run in lineage: just filter for id_run
  if (length(run_lineage) == 1L) {
    return(self$interpolate_sql("(select * from {base_read_expr} where id_run = {id_run})"))
  }

  # map each id_run in lineage to its distance from the requested run; used to
  # find the minimum distance. e.g. if run_lineage is (3, 2, 0) we get
  # case id_run when 3 then 1 when 2 then 2 when 0 then 3 else 999999 end
  run_case <- self$interpolate_sql(
    "case b.id_run {when_clauses} else 999999 end",
    when_clauses = glue::glue_sql_collapse(
      self$interpolate_sql("when {run_lineage} then {seq_along(run_lineage)}"),
      sep = " "
    )
  )

  ctes <- list()

  # return one row per tuple of available data within lineage
  ctes[["data_present"]] <- self$interpolate_sql(
    r"[
    select distinct
      {`distinctness_cols`*}
    from
      {base_read_expr}
    where
      id_run in ({run_lineage*})
    ]"
  )

  # Special case for id_period: need self-join on id_period AND id_period=0;
  # currently only relevant for pred_data_t, but let's generalize just in case
  if ("id_period" %in% inherit_by) {
    join_conditions <- lapply(
      inherit_by,
      function(col) {
        if (col == "id_period") {
          # special case for id_period: self-join data_present to allow for
          # id_period=0 fallback
          return(self$interpolate_sql("(a.{`col`} = b.{`col`} or b.{`col`} = 0)"))
        }
        self$interpolate_sql("a.{`col`} = b.{`col`}")
      }
    )
    # reduce data_present to one row per most specific id_run
    ctes[["best_run"]] <- self$interpolate_sql(
      r"[
      select
        {group_cols},
        -- arg_min returns id_run for the single row where run_case is minimal
        arg_min(b.id_run, {run_case}) as id_run
      from
        data_present a,
        data_present b
      where
        {glue::glue_sql_collapse(join_conditions, sep = " and ")}
      group by
        {group_cols}
      ]",
      group_cols = glue::glue_sql_collapse(
        self$interpolate_sql("b.{`inherit_by`}"),
        sep = ", "
      )
    )
  } else if (length(inherit_by) > 0L) {
    # general case: find minimum distance id_run for each tuple of inheritance key cols
    ctes[["best_run"]] <- self$interpolate_sql(
      r"[
      select
        {group_cols},
        arg_min(b.id_run, {run_case}) as id_run
      from
        data_present b
      group by
        {group_cols}
      ]",
      group_cols = glue::glue_sql_collapse(
        self$interpolate_sql("b.{`inherit_by`}"),
        sep = ", "
      )
    )
  } else {
    # no inheritance keys: the nearest run holding any data wins
    ctes[["best_run"]] <- self$interpolate_sql(
      "select arg_min(b.id_run, {run_case}) as id_run from data_present b"
    )
  }

  # use a semi join to filter the table using best_run
  self$interpolate_sql(
    r"[(
    with
      data_present as (
        {ctes[["data_present"]]}
      ),
      best_run as (
        {ctes[["best_run"]]}
      )
    from
      {base_read_expr} c
    semi join
      best_run b
      using ({`distinctness_cols`*})
    where
      c.id_run in ({run_lineage*})
    )]"
  )
}

#' @describeIn evoland_db_util Gets one read expression for the lineages of several runs of a
#' run-scoped table, scanning the table once rather than once per run. Each run reads every
#' slice from the closest run in its lineage that holds it, as with
#' `get_evoland_db_read_expr()`; the rows carry the reading run as `id_run`, so a slice that
#' several runs inherit appears once for each of them.
#' @param db The `evoland_db` instance
#' @return A SQL expression for a subquery with the columns of the table
lineage_read_expr <- function(db, table_name, id_run) {
  inherit_by <- inherit_by_cols(db, table_name)
  stopifnot("table must be run-scoped, with inherit_by" = length(inherit_by) > 0L)

  id_run <- unique(as.integer(id_run))
  runs <- run_hierarchy(db)
  lineages <- lapply(id_run, \(run) get_lineage(runs, run))

  db$interpolate_sql(
    r"[(
    with
      -- inlined rather than registered on the connection, so that the expression stands on
      -- its own wherever it is used; 2000 runs six deep cost about 0.7 s more to plan
      lineage as (
        select
          unnest([{rep(id_run, lengths(lineages))*}]::integer[]) as id_run,
          unnest([{unlist(lineages)*}]::integer[]) as id_run_ancestor,
          unnest([{sequence(lengths(lineages))*}]::integer[]) as depth
      ),
      data_present as (
        select distinct
          {`c("id_run", inherit_by)`*}
        from
          {db$get_read_expr(table_name)}
        where
          id_run in (select id_run_ancestor from lineage)
      ),
      -- the closest ancestor holding each slice, per reading run
      best_run as (
        select
          l.id_run,
          {slice_cols},
          arg_min(d.id_run, l.depth) as id_run_ancestor
        from
          lineage l
          inner join data_present d on d.id_run = l.id_run_ancestor
        group by
          l.id_run,
          {slice_cols}
      )
    select
      c.* replace (b.id_run as id_run)
    from
      {db$get_read_expr(table_name)} c
      inner join best_run b on c.id_run = b.id_run_ancestor
      and {slice_join}
    )]",
    slice_cols = glue::glue_sql_collapse(db$interpolate_sql("d.{`inherit_by`}"), sep = ", "),
    slice_join = glue::glue_sql_collapse(
      db$interpolate_sql("c.{`inherit_by`} = b.{`inherit_by`}"),
      sep = " and "
    )
  )
}

# The columns that form one slice of inheritance through the run lineage, or NULL for a table
# that is not run-scoped
inherit_by_cols <- function(db, table_name) {
  if (table_name %in% names(EVOLAND_SCHEMA)) {
    return(EVOLAND_SCHEMA[[table_name]][["inherit_by"]])
  }
  db$get_table_metadata(table_name)[["inherit_by"]]
}

# id_run and parent_id_run of every run; every read through a lineage resolves one, so it is
# read once per change of runs_t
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
#' giving the catalog and data path the daemons connect to otherwise.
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
        identical(.evoland_worker_db$catalog, catalog)
      if (!connected) {
        assign(
          ".evoland_worker_db",
          evoland.plus::evoland_db$new(catalog = catalog, data_path = data_path),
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
