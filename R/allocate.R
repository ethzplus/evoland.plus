#' Allocate land use change
#'
#' @description
#' *Allocation* places the projected quantity of change in space: for each period, it turns
#' the land use at the start of the period (the *anterior* land use) into the land use at its
#' end (the *posterior* land use), given the transition potentials and the demanded transition
#' rates.
#'
#' `allocate()` runs a contiguous sequence of periods for one or more runs. For each period it
#'
#' 1. predicts the transition potentials if `trans_pot_t` does not hold them yet, see
#'    [predict_trans_pot()];
#' 2. builds the allocation context: the anterior land use, the allocation-ready potentials
#'    ([trans_pot_v()]), the viable transitions, the quantity of change per
#'    transition and the allocation parameters;
#' 3. hands the context to the allocator, once per run, which returns the posterior land use;
#' 4. commits the land use of all runs to `lulc_data_t`, in which the neighbor predictors of the
#'    next period are counted, see [neighbor_predictors].
#'
#' `allocate_one_period()` runs steps 1-3 for one period and returns the land use without
#' committing it. Use it to write your own loop: edit `trans_pot_t` between prediction and
#' allocation (e.g. theory-driven shifts in potential due to policy interventions), edit the
#' allocated land use afterwards, or draw an ensemble of single-period realizations. Commit it
#' with `db$commit(x, "lulc_data_t", method = "upsert")`.
#'
#' The allocator is one of [alloc_clumpy_spec()] (stochastic, unbiased; the default),
#' [alloc_greedy_spec()] (deterministic rank-and-fill) or [alloc_dinamica_spec()] (Dinamica
#' EGO's expander and patcher). It is not recorded: to document it, add a column to
#' [runs_t].
#'
#' # Runs, branches and seeds
#'
#' `allocate()` takes a vector of runs, e.g. an ensemble of stochastic realizations, or runs
#' that branch off one another. Each must have a parent: a root run, such as the base run 0,
#' is intended to hold observed LULC data, so allocating into it is an error. `allocate()` reads
#' two columns of [runs_t]:
#'
#' - `id_period_eval_start`: the period a run *branches off* its parent. The run allocates the
#'   periods of `id_periods` from this one on, and reads the earlier ones from its lineage.
#'   Without it, the run allocates every period of `id_periods`.
#' - `rng_seed`: before allocating a period, R's default random number generator is seeded
#'   with `rng_seed + id_period`, so that a run's land use replays whichever runs it is allocated
#'   with, and on whichever process.
#'   Runs without a seed draw from the caller's generator. Seeding does not change the state
#'   of the caller's generator.
#'
#' Periods are allocated one after the other. Within a period, all runs that have reached it are
#' allocated, spread over the mirai daemons of `compute` (see [map_evoland()]), and their land
#' use is committed once all are done. This way a branch finds the land use of the run it
#' branches off. Transition potentials are predicted beforehand, on the calling process.
#'
#' In the period it branches off, a run reuses what its parent already has:
#'
#' - It allocates on its parent's transition potentials, unless it holds one of their inputs
#'   itself: anterior land use, predictors before that period, models ([trans_models_t]),
#'   potentials, or transition viability ([trans_viability_t]).
#' - If it also holds no rates or allocation parameters, it shares its parent's allocation
#'   context, which is built once for all such branches.
#'
#' The demanded quantity of change is, for each transition viable in the run (see
#' [trans_viability_t]), `rate * n_anterior` cells, where `rate` is the transition's
#' rate in `trans_demand_t` for the posterior period and `n_anterior` the number of cells of its
#' anterior class in the anterior land use. Transitions without a rate change no cells.
#' The quantities are rounded to whole cells per anterior class, so that its transitions never
#' demand more cells than it has: together they demand `round(sum(rate) * n_anterior)` cells.
#' Each gets its quantity rounded down, and the cells left over go to the transitions with the
#' largest fractions, among equal fractions to the lowest `id_trans`.
#'
#' Allocation stops with an error if the potentials of a transition cannot meet its demand.
#' This happens if no cell has a positive potential, or if the potentials are concentrated on
#' fewer cells than the transition demands; see [trans_pot_v()].
#'
#' How closely the allocated land use meets the demand depends on the allocator: the
#' greedy allocator meets it exactly where enough candidate cells exist, CLUMPY's uSAM on
#' average and its uPAM to within a patch, see [alloc_clumpy_spec()]. Dinamica EGO meets it
#' unless other transitions take the cells it draws from, see [alloc_dinamica_spec()].
#'
#' The rates are not adjusted when an allocator misses the demand: the next period applies its
#' rates to the land use the run actually has. A gap that persists points at the transition
#' potentials. To diagnose it, compare the demanded and realized cells per transition in
#' [trans_rates_v()], and the class areas of the run in [lulc_area_v()] with those of
#' [trans_rate_areas()], which the run would have if it had met its rates exactly in every
#' period since the last observed one.
#'
#' @param db An [evoland_db] instance.
#' @param id_periods Integer vector of contiguous posterior period IDs to simulate.
#' @param id_period_post Integer posterior period ID.
#' @param allocator An allocator specification, see Description.
#' @param select_score Character; mlr3 measure ID (e.g. `"classif.auc"`) used to select the
#'   model for prediction, see [predict_trans_pot()].
#' @param select_maximize Logical; maximize (`TRUE`) or minimize (`FALSE`) `select_score`.
#' @param id_run Integer vector of distinct runs to allocate, none of them a root run. Each
#'   reads its anterior land use, demand and allocation parameters through its lineage, and its
#'   allocated land use is written under it. For `allocate_one_period()`, several runs must
#'   share their ancestor `potentials_ancestor` generations up, and are all allocated on the
#'   context read under that ancestor. It is an error if one of them, or a run between it and
#'   that ancestor, holds anterior land use, transition viability, rates of the period or
#'   allocation parameters of its own. Allocate such runs one at a time, or with `allocate()`.
#' @param potentials_ancestor Integer; how many generations up the lineage of `id_run` to
#'   take the transition potentials from: `0` (default) the run itself, `1` its parent, `2` its
#'   grandparent. They are predicted under that run if missing. Use `1` to let sibling runs
#'   (e.g. a Monte Carlo ensemble of allocations) share their parent's potentials. `2` only
#'   makes sense if the parent's siblings share the same transition potentials too. `allocate()`
#'   takes the parent's potentials where a run branches off, see Description.
#' @param force_predict Logical; if `TRUE`, predict the transition potentials even if
#'   `trans_pot_t` already holds them for that run and the period. With `FALSE`, allocating a
#'   run's periods again reuses the potentials predicted from the land use of the earlier
#'   allocation.
#' @param checkpoint Logical; if `TRUE`, run the database's `$checkpoint()` once, after the
#'   last period (default `FALSE`). Every allocated period adds a snapshot to the catalog,
#'   and DuckLake neither expires snapshots nor merges small files on its own, so a study
#'   that runs many realizations grows until it is checkpointed. Set it on the last call of
#'   a batch, or call `db$checkpoint()` once the batch is done. Leave it off when other
#'   processes allocate into the same database at the same time: a checkpoint rewrites files
#'   they may be reading. How many snapshots it expires depends on the retention set on the
#'   database, see [ducklake_db].
#' @param compute Name of the mirai compute profile to allocate the runs of a period on, see
#'   [map_evoland()].
#'
#' @return `allocate()`: called for its side effects on `lulc_data_t` and `trans_pot_t`;
#'   returns `NULL` invisibly. `allocate_one_period()`: an [lulc_data_t] with the posterior
#'   land use of each run.
#'
#' @name allocate
#' @include evoland_db.R
NULL

#' @rdname allocate
#' @export
allocate <- function(
  db,
  id_periods,
  allocator = alloc_clumpy_spec(),
  select_score,
  select_maximize,
  id_run,
  force_predict = FALSE,
  checkpoint = FALSE,
  compute = "default"
) {
  stopifnot(
    "allocator must be an allocator specification, e.g. alloc_clumpy_spec()" = {
      inherits(allocator, "allocator_spec")
    },
    "checkpoint must be TRUE or FALSE" = is_scalar_logical(checkpoint),
    "id_periods must be integers" = is_integerish(id_periods),
    "id_periods must be contiguous" = all(diff(id_periods) == 1L),
    "id_periods must be in periods_t" = all(id_periods %in% db$periods_t[["id_period"]]),
    "id_run must be distinct integers" = {
      length(id_run) > 0L && is_integerish(id_run) && !anyDuplicated(id_run)
    }
  )
  assert_no_root_runs(db$runs_t, id_run)
  # e.g. Dinamica's setup, before anything is predicted or written
  allocator$check()

  schedule <- allocation_schedule(db, as.integer(id_periods), as.integer(id_run))
  schedule[,
    .(periods = paste(id_period, collapse = " -> ")),
    by = id_run
  ][,
    message("Allocating with ", allocator$name, ": run ", id_run, ", periods ", periods),
    by = id_run
  ]
  n_workers <- n_evoland_workers(compute)

  for (id_period_post in id_periods) {
    todo <- schedule[id_period == id_period_post]

    # on the calling process, so that runs sharing potentials do not predict them twice
    for (potentials_run in unique(todo[["potentials_run"]])) {
      predict_trans_pot(
        db,
        id_period_post = id_period_post,
        select_score = select_score,
        select_maximize = select_maximize,
        force = force_predict,
        id_run = potentials_run
      )
    }

    # the runs sharing a context, dealt out to at most as many items as there are workers
    items <-
      todo[,
        chunk := (data.table::rowid(context_run, potentials_run) - 1L) %% n_workers
      ] |>
      split(by = c("context_run", "potentials_run", "chunk")) |>
      unname()

    posterior <-
      map_evoland(
        items = items,
        worker_fun = allocate_on_context,
        parent_db = db,
        compute = compute,
        id_period_post = id_period_post,
        allocator = allocator
      ) |>
      data.table::rbindlist() |>
      as_lulc_data_t()

    db$commit(posterior, "lulc_data_t", method = "upsert")
  }

  if (checkpoint) {
    db$checkpoint()
  }

  invisible(NULL)
}

#' @rdname allocate
#' @export
allocate_one_period <- function(
  db,
  id_period_post,
  allocator = alloc_clumpy_spec(),
  select_score,
  select_maximize,
  id_run,
  potentials_ancestor = 0L,
  force_predict = FALSE
) {
  stopifnot(
    "allocator must be an allocator specification, e.g. alloc_clumpy_spec()" = {
      inherits(allocator, "allocator_spec")
    },
    "id_period_post must be a single integer" = is_scalar_integerish(id_period_post),
    "id_run must be distinct integers" = {
      length(id_run) > 0L && is_integerish(id_run) && !anyDuplicated(id_run)
    },
    "potentials_ancestor must be a single integer, 0 or more" = {
      is_scalar_integerish(potentials_ancestor) && potentials_ancestor >= 0L
    }
  )
  runs <- db$runs_t
  assert_no_root_runs(runs, id_run)
  allocator$check()
  id_run <- as.integer(id_run)

  # the run potentials_ancestor generations up the lineage, the run itself for 0
  lineages <- lapply(id_run, get_lineage, runs_t = runs)
  potentials_run <- vapply(lineages, `[`, integer(1L), potentials_ancestor + 1L)
  if (anyNA(potentials_run)) {
    stop(
      glue::glue(
        "Run {id_run[is.na(potentials_run)][1L]} has no ancestor ",
        "{potentials_ancestor} generations up"
      ),
      call. = FALSE
    )
  }
  potentials_run <- unique(potentials_run)
  stopifnot(
    "if allocating for multiple runs, they must share their ancestor potentials_ancestor generations up" = {
      length(potentials_run) == 1L
    }
  )
  if (length(id_run) > 1L) {
    below_ancestor <- unique(unlist(lapply(lineages, `[`, seq_len(potentials_ancestor))))
    assert_no_own_context(db, id_period_post, below_ancestor, context_run = potentials_run)
  }

  predict_trans_pot(
    db,
    id_period_post = id_period_post,
    select_score = select_score,
    select_maximize = select_maximize,
    force = force_predict,
    id_run = potentials_run
  )

  item <- data.table::data.table(
    id_run = id_run,
    rng_seed = runs[.(ids), on = "id_run", rng_seed, env = list(ids = I(id_run))],
    # a single run reads its own anterior land use, rates and allocation parameters
    context_run = if (length(id_run) == 1L) id_run else potentials_run,
    potentials_run = potentials_run
  )

  allocate_on_context(
    item = item,
    db = db,
    id_period_post = id_period_post,
    allocator = allocator
  )
}

# Errors on root runs, which are intended to hold observed LULC data: allocating an observed
# period would overwrite it, and an extrapolated one would mix simulated with observed land use
assert_no_root_runs <- function(runs, id_run) {
  roots <- intersect(id_run, runs[["id_run"]][is.na(runs[["parent_id_run"]])])
  if (length(roots) > 0L) {
    stop(
      glue::glue(
        "Cannot allocate into root runs: {toString(roots)}. A root run is intended to ",
        "hold observed LULC data; allocate into a child run, see ?runs_t"
      ),
      call. = FALSE
    )
  }
}

# Errors if runs hold rows of their own that the allocation context of `context_run`, their
# ancestor, ignores; see inst/own_context_rows.sql
assert_no_own_context <- function(db, id_period_post, id_run, context_run) {
  own_rows <- db$get_query(
    read_sql("own_context_rows.sql"),
    lulc_read_expr = own_rows_read_expr(db, "lulc_data_t"),
    demand_read_expr = own_rows_read_expr(db, "trans_demand_t"),
    params_read_expr = own_rows_read_expr(db, "alloc_params_t"),
    viability_read_expr = own_rows_read_expr(db, "trans_viability_t")
  )
  if (nrow(own_rows) > 0L) {
    holders <- own_rows[, .(runs = toString(id_run)), by = table_name]
    stop(
      glue::glue(
        "Cannot allocate period {id_period_post} of several runs on the context of run ",
        "{context_run}, which ignores rows that runs hold themselves:\n",
        "{paste(glue::glue_data(holders, '  {table_name}: runs {runs}'), collapse = '\n')}\n",
        "  Allocate the runs one at a time, or with allocate()",
        .trim = FALSE
      ),
      call. = FALSE
    )
  }
}

# Which run allocates which period, on whose potentials and allocation context: one row per
# run and period, ordered by period; see inst/allocation_schedule.sql.
allocation_schedule <- function(db, id_periods, id_run) {
  runs <- db$runs_t[.(ids), on = "id_run", env = list(ids = I(id_run))]
  unknown <- runs[is.na(description)]
  if (nrow(unknown) > 0L) {
    stop(glue::glue("Runs not in runs_t: {toString(unknown[['id_run']])}"), call. = FALSE)
  }
  late <- runs[id_period_eval_start > max(id_periods)]
  if (nrow(late) > 0L) {
    stop(
      glue::glue(
        "Runs {toString(late[['id_run']])} branch off after the last of id_periods ",
        "(id_period_eval_start {toString(late[['id_period_eval_start']])})"
      ),
      call. = FALSE
    )
  }

  db$get_query(
    read_sql("allocation_schedule.sql"),
    id_run = id_run,
    id_period_first = min(id_periods),
    id_period_last = max(id_periods),
    runs_read_expr = db$get_read_expr("runs_t"),
    lulc_read_expr = own_rows_read_expr(db, "lulc_data_t"),
    pred_read_expr = own_rows_read_expr(db, "pred_data_t"),
    models_read_expr = own_rows_read_expr(db, "trans_models_t"),
    pot_read_expr = own_rows_read_expr(db, "trans_pot_t"),
    demand_read_expr = own_rows_read_expr(db, "trans_demand_t"),
    params_read_expr = own_rows_read_expr(db, "alloc_params_t"),
    viability_read_expr = own_rows_read_expr(db, "trans_viability_t")
  )
}

# Every run's own rows of a table, as stored; an empty stand-in for a table that does not exist
# yet, e.g. trans_pot_t before the first prediction
own_rows_read_expr <- function(db, table_name) {
  if (table_name %in% db$list_tables()) {
    return(db$get_read_expr(table_name))
  }
  DBI::SQL(
    "(select null::integer as id_run, null::integer as id_period,
      null::integer as id_period_post where false)"
  )
}

# Allocate each run of `item` (a data.table with id_run, rng_seed, context_run and
# potentials_run, the last two the same for all rows) on one allocation context; the worker
# of allocate(). Returns the posterior land use of all runs as one lulc_data_t.
allocate_on_context <- function(item, db, id_period_post, allocator) {
  ctx <- allocation_context(
    db,
    id_period_post,
    item[["context_run"]][1L],
    item[["potentials_run"]][1L]
  )

  # seeded runs leave the caller's generator as it was; unseeded ones draw from it in turn
  caller_rng <- get_rng_state()
  on.exit(set_rng_state(caller_rng), add = TRUE)

  posteriors <- lapply(seq_len(nrow(item)), function(i) {
    run <- item[["id_run"]][i]
    seed <- item[["rng_seed"]][i]
    if (is.na(seed)) {
      set_rng_state(caller_rng)
    } else {
      # R's default generator, whichever the process uses: mirai daemons use L'Ecuyer-CMRG
      set.seed(
        (seed + id_period_post) %% .Machine$integer.max,
        kind = "default",
        normal.kind = "default",
        sample.kind = "default"
      )
    }

    message(glue::glue(
      "  {allocator$name}: run {run}, period {id_period_post - 1L} -> {id_period_post}"
    ))
    ctx$id_run <- run
    posterior <- allocator$one_period(ctx)
    if (is.na(seed)) {
      caller_rng <<- get_rng_state()
    }

    n_changed <- ctx$anterior[posterior, on = "id_coord", sum(id_lulc != i.id_lulc)]
    message(glue::glue("  Changed {n_changed} of {nrow(posterior)} cells"))

    posterior[, .(id_run = run, id_coord, id_lulc, id_period = id_period_post)]
  })

  as_lulc_data_t(data.table::rbindlist(posteriors))
}

# Everything an allocator reads, gathered in one place. Allocators get this list and never
# touch the database themselves. `grid` serves the raster-based allocators (CLUMPY, Dinamica),
# see coords_grid().
allocation_context <- function(db, id_period_post, id_run, potentials_run) {
  id_period_anterior <- id_period_post - 1L

  anterior <- db$get_query(
    "select id_coord, id_lulc
     from {db$get_read_expr('lulc_data_t', id_run = id_run)}
     where id_period = {id_period_anterior}
     order by id_coord"
  )
  if (nrow(anterior) == 0L) {
    stop(
      glue::glue("No LULC data for run {id_run} in the anterior period {id_period_anterior}"),
      call. = FALSE
    )
  }

  viable_trans <-
    viable_trans_meta(db, id_run = id_run)[, .(id_trans, id_lulc_anterior, id_lulc_posterior)] |>
    data.table::setorder(id_trans)
  stopifnot("No viable transitions found" = nrow(viable_trans) > 0L)

  rates <- db$get_query(
    "select id_period, id_trans, rate
     from {db$get_read_expr('trans_demand_t', id_run = id_run)}
     where id_period = {id_period_post}"
  )
  assert_outflow_rates(rates, viable_trans, id_run)

  # one quantity of change for every allocator: the rate's share of the anterior class
  quota <-
    anterior[, .(n_anterior = .N), by = .(id_lulc_anterior = id_lulc)][
      rates[viable_trans, on = "id_trans"],
      on = "id_lulc_anterior"
    ][, `:=`(
      rate = data.table::fcoalesce(rate, 0),
      n_anterior = data.table::fcoalesce(n_anterior, 0L)
    )][,
      quota := quota_cells(rate, n_anterior, id_trans),
      by = id_lulc_anterior
    ][, .(id_trans, rate, n_anterior, quota)]

  potentials <- trans_pot_v(
    db,
    id_period_post,
    id_run = id_run,
    id_run_trans_pot = potentials_run
  )

  # The expected change of a transition is the sum of its potentials. Closing a cell's
  # potentials to at most 1 lowers it below the demand where they are concentrated on few cells,
  # and it is 0 where no cell has a positive potential: the allocators would then place less
  # change than demanded, or distort its distribution. Half a cell is within the rounding of
  # the quota.
  unreachable <-
    potentials[, .(reachable = sum(value)), by = id_trans][
      quota,
      on = "id_trans"
    ][,
      reachable := data.table::fcoalesce(reachable, 0)
    ][
      rate * n_anterior - reachable > 0.5
    ]
  if (nrow(unreachable) > 0L) {
    shortfalls <- glue::glue_data(
      unreachable,
      "  id_trans {id_trans}: {quota} cells demanded, {round(reachable, 1)} reachable"
    )
    stop(
      glue::glue(
        "The potentials of period {id_period_post} cannot meet the demand of run {id_run}:\n",
        "{paste(shortfalls, collapse = '\n')}\n",
        "  Lower the rates in trans_demand_t, or check the potentials with trans_pot_v()",
        .trim = FALSE
      ),
      call. = FALSE
    )
  }

  alloc_params <- db$get_query(
    "from {db$get_read_expr('alloc_params_t', id_run = id_run)}"
  )

  list(
    id_run = id_run,
    id_period_post = id_period_post,
    anterior = anterior,
    viable_trans = viable_trans,
    quota = quota,
    potentials = potentials,
    alloc_params = alloc_params,
    # every context lays the same coordinate points out, which takes a quarter second per
    # million of them
    grid = db$cached("coords_grid", coords_grid(db$coords_minimal), tables = "coords_t")
  )
}

# The whole cells that the rates of all transitions out of one anterior class demand from its
# `n_anterior` cells, by largest remainder: the class loses round(sum(rate) * n_anterior) cells,
# so never more than it has; each transition gets its share rounded down, and the cells left
# over go to the largest remainders, among equal ones to the lowest id_trans. A transition
# without a rate gets NA and takes no part.
quota_cells <- function(rate, n_anterior, id_trans) {
  cells <- rate * n_anterior
  whole <- floor(cells)
  n_left <- round(sum(cells, na.rm = TRUE)) - sum(whole, na.rm = TRUE)
  rounded_up <- order(whole - cells, id_trans, na.last = NA)[seq_len(n_left)]
  whole[rounded_up] <- whole[rounded_up] + 1
  as.integer(whole)
}

#' Allocator specifications
#'
#' @description
#' An allocator specification names an allocation algorithm and carries its arguments; pass it
#' to [allocate()]. The arguments are checked when the specification is created, so that a
#' mistake surfaces before anything is predicted or written.
#'
#' @details
#' A specification is a list of class `allocator_spec` with
#' - `name`: a label for messages;
#' - `args`: the arguments it was created with;
#' - `check()`: called by [allocate()] before anything else, e.g. to check that an external
#'   program is installed;
#' - `one_period(ctx)`: takes the allocation context [allocate()] builds and returns the
#'   posterior land use as a data.table with `id_coord` and `id_lulc`, one row per row of
#'   `ctx$anterior`.
#'
#' @param name Character, label for messages.
#' @param args Named list, the specification's arguments.
#' @param one_period Function of the allocation context, see Details.
#' @param check Function without arguments, see Details.
#' @param x An allocator specification.
#' @param ... Ignored.
#'
#' @name allocator_spec
#' @keywords internal
new_allocator_spec <- function(name, args, one_period, check = function() invisible(NULL)) {
  stopifnot(
    "name must be a single string" = is_scalar_character(name),
    "args must be a list" = is.list(args),
    "one_period must be a function of one argument, the allocation context" = {
      is.function(one_period) && length(formals(one_period)) == 1L
    },
    "check must be a function without arguments" = {
      is.function(check) && length(formals(check)) == 0L
    }
  )
  structure(
    list(name = name, args = args, one_period = one_period, check = check),
    class = "allocator_spec"
  )
}

#' @rdname allocator_spec
#' @export
print.allocator_spec <- function(x, ...) {
  cat("Allocator:", x[["name"]], "\n")
  for (arg in names(x[["args"]])) {
    cat("  ", arg, ": ", deparse1(x[["args"]][[arg]]), "\n", sep = "")
  }
  invisible(x)
}
