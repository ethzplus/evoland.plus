TRANS_DEMAND_T <- table_spec(
  "trans_demand_t",
  columns = c(
    id_run = "int",
    id_period = "int",
    id_trans = "int",
    rate = "float"
  ),
  descriptions = c(
    id_run = "Foreign key to [runs_t]",
    id_period = "Foreign key to [periods_t]",
    id_trans = "Foreign key to [trans_meta_t]",
    rate = paste(
      "Transition rate: count of transitions in (id_trans, id_period) over number of cells",
      "of id_lulc_anterior at the start of id_period"
    )
  ),
  key_cols = c("id_run", "id_period", "id_trans"),
  inherit_by = c("id_period", "id_trans")
)

#' Create Transition Demand Table
#'
#' Creates a trans_demand_t table that stores the change a run demands, per period and
#' transition. A row holds a rate: the share of the cells of the anterior class that
#' [allocate()] is asked to change in that period. The rows of observed periods hold the
#' observed rates, which a hindcast is asked to reproduce.
#' [derive_trans_demand_t()] finds the rates of both for a run.
#'
#' A run inherits rates per period and transition, see [runs_t]. A rate of 0 demands that the
#' transition does not happen. Without a row, a transition takes the rate of the closest ancestor
#' that has one, and does not happen if there is none.
#'
#' `rate` sets the quantity of change: [allocate()] demands `rate * n_anterior` cells of each
#' transition, in whole cells, with `n_anterior` taken from the anterior land use it allocates
#' from. The rates a run reads for the transitions out of one class may not sum above 1, as the
#' class would lose more cells than it has: [allocate()] and `trans_rate_areas()` stop with an
#' error. This can happen if a run holds some rates of a class itself and inherits the others.
#' [trans_rates_v()] returns the demanded cells of a run, next to the ones it changed.
#' How closely the allocators meet the demand differs, see [allocate()].
#'
#' @section Deriving rates:
#' `derive_trans_demand_t()` returns the rates of a run, ready to commit. The observed rates
#' are, per period and transition, the share of the cells of `id_lulc_anterior` that turned
#' into `id_lulc_posterior`, in the observed periods of the run's land use, which is simulated
#' where the run has allocated them, see [runs_t]. A transition of [trans_meta_t] that did not
#' happen in a period gets a rate of 0. It gets no row if its anterior class had no cells, as the
#' rate is undefined then. `method` chooses whether and how the extrapolated periods get rates
#' too:
#'
#' - `"observed"`: the observed rates only.
#' - `"trend"`: the observed rates, and a trend for the extrapolated periods.
#'   Per transition, the logit of the rate is regressed on the mid date of the period, which
#'   keeps the extrapolated rates between 0 and 1.
#'   The observed rates are rescaled to the mean length of the observed periods for this, and
#'   the extrapolated rates to the length of their own period.
#'   Periods in which a transition did not happen are left out of its regression, and a
#'   transition that never happened gets a rate of 0. One without an observed rate gets no row.
#'   If the extrapolated outflows of a class sum above 1, they are scaled down to sum to 1.
#'   The regressions take no scenario.
#' - `"targets"`: the observed rates, and the rates a linear program finds to take the
#'   landscape from its last observed state to class `targets` over the extrapolated
#'   periods, staying within the envelope of observed rates where the targets allow; see
#'   [trans_rates_solver]. Transitions it does not need or the run disallows get a rate of 0. The
#'   solver's diagnostics, how far it departed from the targets and from observed history, are
#'   attached to the result as the attribute `"diagnostics"` (see `diagnostics` in
#'   [trans_rate_lp]). Committing the rates discards them.
#'
#' Rates are per period, not per year, and the rates of observed periods stay as observed. Where
#' `"trend"` and `"targets"` relate periods of unequal length (`period_length_d` of
#' [periods_t]), they rescale the rates of each class: the share of the class that persists
#' compounds over time, and the transitions divide the rest in proportion to their rates.
#'
#' The `...` of `method = "targets"` carry the scenario, everything else comes from `db`:
#'
#' - `targets`: a data.table with `id_lulc` and either `area` (cells) or `share` (of the
#'   landscape), for every class of the last observed period.
#' - `shapes`: a data.table with `id_lulc` and `shape`, the elicited trajectory per class;
#'   `NULL` (the default) for none.
#' - the solver options of [trans_rate_lp], such as the penalty weights, `monotone`,
#'   `terminal_band` and `max_reachability_ratio`.
#'
#' `"observed"` and `"trend"` take no `...`.
#'
#' @name trans_demand_t
#' @include ducklake_db_utils.R
#'
#' @param x A list or data.frame coercible to a data.table
#'
#' @eval table_spec_rd(TRANS_DEMAND_T)
#' @export
as_trans_demand_t <- function(x) {
  as_table_t(x, TRANS_DEMAND_T)
}

#' @rdname trans_demand_t
#' @param db An [evoland_db] instance
#' @param id_run Integer; the run whose land use is read, through its lineage, and whose
#'   `id_run` the rates carry
#' @param method One of `"observed"`, `"trend"` or `"targets"`, see Deriving rates
#' @export
derive_trans_demand_t <- function(
  db,
  id_run = 0L,
  method = c("observed", "trend", "targets"),
  ...
) {
  method <- match.arg(method)
  periods <- db$periods_t
  # a run's lineage also holds the land use it allocated, which is not history
  history <-
    observed_trans_rates(db, id_run)[id_period %in% periods[is_extrapolated == FALSE, id_period]]
  observed <- as_trans_demand_t(history[, !"n_anterior"])

  if (method != "targets") {
    chkDots(...)
  }
  switch(
    method,
    observed = observed,
    trend = rbind(observed, extrapolate_trans_rates(history, periods, db$trans_meta_t)) |>
      as_trans_demand_t(),
    targets = {
      solver <- trans_rate_program(db, id_run, periods, observed, ...)
      solver$solve()
      rbind(observed, solver$trans_demand_t(id_run)) |>
        as_trans_demand_t() |>
        structure(diagnostics = solver$diagnostics)
    }
  )
}

# The rates realized in the land use of a run's lineage, in every period it covers, of every
# transition whose anterior class has cells at the start of the period, `n_anterior` of them
observed_trans_rates <- function(db, id_run) {
  stopifnot("id_run must be a single integer" = is_scalar_integerish(id_run))
  meta_expr <- db$get_read_expr("trans_meta_t")

  db$get_query(
    r"{
    with trans_v as (from {trans_read_expr(db, id_run)}),
    counts as (
      select
        id_period,
        id_lulc_anterior,
        id_lulc_posterior,
        count(*) as n
      from
        trans_v
      group by
        id_period, id_lulc_anterior, id_lulc_posterior
    ),
    totals as (
      select
        id_period,
        id_lulc_anterior,
        sum(n) as n_anterior
      from
        counts
      group by
        id_period, id_lulc_anterior
    )
    select
      {id_run} as id_run,
      t.id_period,
      m.id_trans,
      coalesce(c.n, 0) / t.n_anterior as rate,
      t.n_anterior
    from
      totals t
      inner join {meta_expr} m using (id_lulc_anterior)
      left join counts c using (id_period, id_lulc_anterior, id_lulc_posterior)
    }"
  )
}

#' Demanded and Realized Transition Rates
#'
#' @description
#' Compares the transition rates a run was asked to allocate with the rates found
#' in its actually allocated land use. Useful to diagnose where allocators cannot
#' meet a given demand. The realized rates are counted like the observed rates in
#' [derive_trans_demand_t()], but for every period, including the ones the run
#' allocated.
#'
#' @param db An [evoland_db] instance
#' @param id_run Optional integer vector of run IDs; `NULL` (default) reads every run.
#'   The rates and land use of each run are read through its lineage.
#'
#' @return A [data.table::data.table()] with one row per run, period and transition that was
#' demanded, also at a rate of 0, or happened. In observed periods the run did not allocate, both
#' rates are the observed ones.
#' - `id_run`, `id_period`, `id_trans`
#' - `count_demanded`: the cells [allocate()] demands for that rate, from the land use the run
#'   itself has at the start of the period; `NA` if there is none.
#'   A transition the run disallows (see [trans_viability_t]) keeps its demand here, although
#'   [allocate()] skips it. Rates of a class that sum above 1 demand more cells here than the
#'   class has, and [allocate()] refuses them.
#' - `rate_demanded`: `rate` from [trans_demand_t].
#'   Both are `NA` if the run has no demand for the transition in that period.
#' - `count_realized`, `rate_realized`: counted from the land use.
#'   0 if the transition did not happen, `NA` if it cannot be counted because the anterior
#'   class has no cells or the period has no land use.
#' @export
trans_rates_v <- function(db, id_run = NULL) {
  stopifnot("id_run must be NULL or integers" = is.null(id_run) || is_integerish(id_run))
  assert_runs_exist(db, id_run)
  db$get_query(
    read_sql("trans_rates.sql"),
    runs_read_expr = db$get_read_expr("runs_t"),
    trans_demand_read_expr = db$get_read_expr("trans_demand_t"),
    trans_viability_read_expr = db$get_read_expr("trans_viability_t"),
    lulc_data_read_expr = db$get_read_expr("lulc_data_t"),
    trans_meta_read_expr = db$get_read_expr("trans_meta_t"),
    all_runs = is.null(id_run)
  )[,
    # allocate() rounds over the transitions the run allows, so the others are kept apart
    count_demanded := quota_cells(rate_demanded, n_anterior, id_trans),
    by = .(id_run, id_period, id_lulc_anterior, is_viable)
  ][, .(
    id_run,
    id_period,
    id_trans,
    count_demanded,
    rate_demanded,
    count_realized,
    rate_realized
  )]
}

# The rates of the extrapolated periods of `periods`, from a linear regression of the logit of
# each id_run's and id_trans' `obs_rates` on the mid date of the period, with `trans_meta`
# resolving id_trans to its anterior class; see observed_trans_rates(), derive_trans_demand_t()
extrapolate_trans_rates <- function(obs_rates, periods, trans_meta) {
  stopifnot(
    inherits(periods, "periods_t"),
    "no extrapolation periods in periods_t" = {
      nrow(periods[is_extrapolated == TRUE]) > 0
    }
  )

  extrap_mean_dates <- periods[is_extrapolated == TRUE, mean_date]
  extrap_id_periods <- periods[is_extrapolated == TRUE, id_period]
  # the length all rates are brought to for the regression; the logit is not linear in the
  # length, so with this one, observed periods of equal length are regressed as observed
  mean_length_d <-
    periods[id_period > 0 & is_extrapolated == FALSE, mean(period_length_d, na.rm = TRUE)]

  # split into list of subtables
  # fit model for each (id_trans) combination
  # extrapolate
  obs_rates |>
    merge(periods, by = "id_period") |>
    _[trans_meta, id_lulc_anterior := i.id_lulc_anterior, on = "id_trans"][,
      rate := rescale_trans_rate(rate, period_length_d[1L], mean_length_d),
      by = .(id_run, id_period, id_lulc_anterior)
    ] |>
    split(by = c("id_run", "id_trans")) |>
    lapply(FUN = \(subtable) {
      # the logit of 0 is infinite; the regression is on the periods with change
      changed <- subtable[rate > 0]
      if (nrow(changed) == 0L) {
        predictions <- -Inf # the logit of a rate of 0
      } else {
        # a whole class of n cells changing has an infinite logit too; (n + 0.5) / (n + 1) is
        # the usual finite stand-in
        changed[
          rate == 1,
          rate := (n_anterior + 0.5) / (n_anterior + 1)
        ]
        mod <- stats::lm(stats::qlogis(rate) ~ mean_date, data = changed)

        predictions <-
          suppressWarnings(stats::predict(
            # suppress warnings (e.g. if model is rank-deficient, i.e. fit using one observed rate)
            mod,
            newdata = data.table::data.table(mean_date = extrap_mean_dates)
          )) |>
          unname() |> # drop names
          c() # concatenation drops attrs (e.g. `non-estim` from predict)
      }

      data.table::data.table(
        # run, trans and anterior class are constants
        id_run = subtable$id_run[1],
        id_trans = subtable$id_trans[1],
        id_lulc_anterior = subtable$id_lulc_anterior[1],
        id_period = extrap_id_periods,
        rate = stats::plogis(predictions)
      )
    }) |>
    data.table::rbindlist() |>
    # each rate is below 1, but the outflows of a class can sum above 1: rescaling takes this as
    # the whole class changing, and returns rates that sum to 1 for any length
    _[periods, period_length_d := i.period_length_d, on = "id_period"][,
      rate := rescale_trans_rate(rate, mean_length_d, period_length_d[1L]),
      by = .(id_run, id_period, id_lulc_anterior)
    ][,
      c("id_lulc_anterior", "period_length_d") := NULL
    ] |>
    as_trans_demand_t()
}

#' @export
validate.trans_demand_t <- function(x, ...) {
  NextMethod()

  stopifnot(
    # the tolerance assert_outflow_rates() allows, for rates a linear program solved for
    "rate is not within [0, 1]" = all(x[["rate"]] >= 0 & x[["rate"]] <= 1 + 1e-9, na.rm = TRUE)
  )

  return(x)
}

#' @export
#' @describeIn trans_demand_t Print a trans_demand_t object, passing params to data.table print
#' @param nrow see [data.table::print.data.table]
#' @param ... For `derive_trans_demand_t(method = "targets")`, `targets`, `shapes` and solver
#'   options, see Deriving rates; for `print()`, passed to [data.table::print.data.table]
print.trans_demand_t <- function(x, nrow = 10, ...) {
  if (!has_spec_cols(x, TRANS_DEMAND_T)) {
    return(NextMethod())
  }
  if (nrow(x) > 0) {
    n_periods <- length(unique(x[["id_period"]]))
    n_trans <- length(unique(x[["id_trans"]]))
    rate_range <- range(x[["rate"]], na.rm = TRUE)

    cat(glue::glue(
      "Transition Demand Table\n",
      "Periods covered: {n_periods}\n",
      "Transition types: {n_trans}\n",
      "Rate range: [{round(rate_range[1], 4)}, {round(rate_range[2], 4)}]\n\n"
    ))
  } else {
    cat("Transition Demand Table (empty)\n")
  }
  NextMethod(nrow = nrow, ...)
  invisible(x)
}

#' @describeIn trans_demand_t Replay the committed rates of a run's extrapolated periods
#' forward from its last observed land use, to recover the class areas they imply.
#' Transitions without a row, or not viable for the run, are implied to be zero, so the
#' residual `1 - sum(rate)` of each class persists. This is what makes a solved trajectory
#' recoverable from a [trans_demand_t] alone, and therefore comparable against the areas an
#' allocation run actually realized.
#'
#' @return `trans_rate_areas()` returns a data.table with `id_lulc`, `id_period` and
#' `area`; `id_period` is the period whose *state* the area describes, so the initial state
#' carries the last observed period.
#' @export
trans_rate_areas <- function(db, id_run = 0L) {
  periods <- db$periods_t
  rates <-
    db$get_query(
      "from {db$get_read_expr('trans_demand_t', id_run = id_run)}
      where id_period in ({periods[is_extrapolated == TRUE, id_period]*})"
    ) |>
    as_trans_demand_t()
  # a run also inherits the rates of transitions it disallows, which allocate() skips
  viable_trans <- viable_trans_meta(db, id_run = id_run)
  assert_outflow_rates(rates, viable_trans, id_run)
  replay_trans_rates(anchor_lulc_data(db, id_run, periods), rates, viable_trans)
}

# Errors if the rates `id_run` resolves to for the transitions of `trans_meta` sum above 1 for a
# class in a period, which would take more cells from the class than it has. The rates of a
# class can come from several runs of the lineage, so no single trans_demand_t shows this. The
# tolerance absorbs the rounding of the sum, and is far below one cell of any class.
assert_outflow_rates <- function(rates, trans_meta, id_run) {
  above <-
    rates[trans_meta, on = "id_trans", nomatch = NULL][,
      .(outflow = sum(rate, na.rm = TRUE)),
      by = .(id_period, id_lulc_anterior)
    ][
      outflow > 1 + 1e-9
    ]
  if (nrow(above) > 0L) {
    outflows <- glue::glue_data(
      above,
      "  id_period {id_period}, id_lulc_anterior {id_lulc_anterior}: {signif(outflow, 4)}"
    )
    stop(
      glue::glue(
        "The rates of run {id_run} out of one class must not sum above 1:\n",
        "{paste(outflows, collapse = '\n')}\n",
        "  Correct them in trans_demand_t, where a run also inherits rates of its ancestors",
        .trim = FALSE
      ),
      call. = FALSE
    )
  }
}

# The class areas `rates` imply, starting from the last period of `lulc_data`, with
# `trans_meta` resolving id_trans to a pair of classes
replay_trans_rates <- function(lulc_data, rates, trans_meta) {
  transitions <-
    rates[
      trans_meta,
      .(id_period, id_lulc_anterior, id_lulc_posterior, rate),
      on = "id_trans",
      nomatch = NULL
    ]

  anchor <- lulc_data[id_period == max(id_period)]
  # a class without cells at the anchor can still gain some
  classes <- unique(c(
    anchor[["id_lulc"]],
    transitions[["id_lulc_anterior"]],
    transitions[["id_lulc_posterior"]]
  ))
  state <- data.table::data.table(
    id_lulc = sort(classes),
    id_period = anchor[["id_period"]][1L]
  )[,
    area := as.numeric(tabulate(match(anchor[["id_lulc"]], id_lulc), .N))
  ]

  step_periods <- sort(unique(transitions[["id_period"]]))
  trajectory <- vector("list", length(step_periods) + 1L)
  trajectory[[1L]] <- state

  for (i in seq_along(step_periods)) {
    moved <-
      transitions[id_period == step_periods[i]][
        state,
        .(id_lulc_anterior, id_lulc_posterior, cells = rate * i.area),
        on = .(id_lulc_anterior = id_lulc),
        nomatch = NULL
      ]

    state <- data.table::copy(state)[, id_period := step_periods[i]]
    state[
      moved[, .(loss = sum(cells)), by = id_lulc_anterior],
      area := area - i.loss,
      on = .(id_lulc = id_lulc_anterior)
    ]
    state[
      moved[, .(gain = sum(cells)), by = id_lulc_posterior],
      area := area + i.gain,
      on = .(id_lulc = id_lulc_posterior)
    ]
    trajectory[[i + 1L]] <- state
  }

  data.table::rbindlist(trajectory)
}
