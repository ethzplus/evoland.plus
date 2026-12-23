#' Demand-driven transition rate solver
#'
#' A coupled linear program that derives per-transition flows from per-class area targets:
#' `derive_trans_demand_t(method = "targets")`, see [trans_demand_t] for when to choose it. The
#' functions here are its diagnostics, which take their inputs from a run in the same way.
#'
#' The model works in three unit layers: scenario targets may be given as a share of the landscape
#' (grid-independent), the LP itself is solved in shares and reported in cells (readable
#' diagnostics), and the result is returned as a [trans_demand_t] of rates for the caller to
#' commit.
#'
#' The program is built and solved by the [trans_rate_lp] class; build one directly to inspect
#' the program, or to solve from inputs that are not in a database. Decision variables are the
#' per-period flows between classes and the per-period class areas. Constraints are the
#' initial condition, row and column closure, total-area conservation, softly penalized
#' per-transition rate bounds derived from observed history, an optional hard monotonic
#' direction per class, and optional soft trajectory-shape and smoothness terms. The
#' objective is a weighted sum of slack penalties, normalized per class so that small classes
#' are not ignored.
#'
#' @section Reachability:
#' Elicited scenario targets are normative and routinely lie outside the envelope of
#' observed transition rates. [trans_rate_reachability()] quantifies this without needing a
#' target, and `method = "targets"` runs it as a precheck: it *reports* how far outside
#' history each target is and only fails on gross violations (see `max_reachability_ratio`).
#' A solver that does not report how far outside history it went is actively misleading, so
#' the diagnostics are attached to the rates it returns, not printed as debug output.
#'
#' @section Solver dependency:
#' The formulation is deliberately kept inside what [lpSolve::lp()] can express. Terms that
#' would usually be written as quadratic penalties (terminal fit, historic preference,
#' fairness across classes) are implemented as their L1 or minimax equivalents, which are
#' linear.
#'
#' `lpSolve` is a *suggested* dependency, because most of evoland.plus never solves a linear
#' program: [trans_rate_bounds()] and [trans_rate_areas()] work without it, while
#' [trans_rate_reachability()] and `method = "targets"` need it installed and say so if it is
#' missing.
#'
#' @name trans_rates_solver
#' @seealso [trans_rate_lp], [trans_demand_t], [trans_meta_t], [periods_t]
NULL

#' @describeIn trans_rates_solver Derive minimum and maximum rate bounds per transition and
#' extrapolated period from the observed rates of a run, for the transitions of
#' [trans_meta_v()] with the run's viability. The rates of each observed period are rescaled to
#' the length of the extrapolated period before the minimum and maximum are taken. Transitions
#' whose anterior class has no cells in a period count as a rate of 0 for that period, as those
#' that did not happen do.
#'
#' @param db An [evoland_db] instance
#' @param id_run Integer; the run whose land use, rates and viability are read, through its
#'   lineage
#' @param include_persistence Whether to reconstruct the `i -> i` diagonal as
#' `1 - sum(rate)` over all transitions out of `i`. The diagonal is not part of
#' [trans_meta_t] but the LP needs it; without it, persistence is left unbounded.
#' @return `trans_rate_bounds()` returns a data.table with `id_trans` (`NA` on the
#' diagonal), `id_lulc_anterior`, `id_lulc_posterior`, `id_period` (the extrapolated period the
#' bounds apply to), `is_viable`, `min_rate`, `max_rate` and `ref_rate` (the historic mean, for
#' the optional historic-preference term).
#' @export
trans_rate_bounds <- function(db, id_run = 0L, include_persistence = TRUE) {
  rate_bounds(
    derive_trans_demand_t(db, id_run),
    db$periods_t,
    trans_meta_v(db, id_run),
    include_persistence
  )
}

#' @describeIn trans_rates_solver Reachability precheck: the areas each class can attain at
#' each extrapolated period under mass balance and *hard* historic maximum rates, ignoring
#' targets. Persistence is left free and minimum rates are not imposed, which makes this
#' the loosest honest question -- "can this class get there at all, given that no
#' transition has ever moved faster than it historically did?".
#'
#' @return `trans_rate_reachability()` returns a data.table with `id_lulc`, `id_period`,
#' `area_init`, `area_min` and `area_max`, in cells.
#' @export
trans_rate_reachability <- function(db, id_run = 0L) {
  periods <- db$periods_t
  trans_rate_program(db, id_run, periods, derive_trans_demand_t(db, id_run))$reachability
}

# The demand program of a run: from its land use in the last observed period, bounded by its
# observed rates
trans_rate_program <- function(db, id_run, periods, observed, ...) {
  trans_rate_lp$new(
    lulc_data = anchor_lulc_data(db, id_run, periods),
    bounds = rate_bounds(observed, periods, trans_meta_v(db, id_run)),
    periods = periods,
    ...
  )
}

# The land use of a run's lineage in the last observed period, which the extrapolated
# periods start from
anchor_lulc_data <- function(db, id_run, periods) {
  anchor <- periods[id_period > 0L & is_extrapolated == FALSE, max(id_period)]
  db$get_query(
    "from {db$get_read_expr('lulc_data_t', id_run = id_run)} where id_period = {anchor}"
  ) |>
    as_lulc_data_t()
}

#' Preparing the inputs of the transition rate solver
#'
#' Unit conversion and label normalization that happen before any program is built. The
#' program itself is in [trans_rate_lp].
#'
#' @name trans_rate_inputs
#' @keywords internal
NULL

#' @describeIn trans_rate_inputs The rate bounds of [trans_rate_bounds()], from tables.
#'
#' @param obs_rates A [trans_demand_t] table of observed rates for a single `id_run`.
#' @param periods A [periods_t] table, used for the true period lengths.
#' @param trans_meta A [trans_meta_t] table with `is_viable`, defining the full set of
#' transitions and their viability.
#' @inheritParams trans_rate_bounds
rate_bounds <- function(obs_rates, periods, trans_meta, include_persistence = TRUE) {
  stopifnot(
    inherits(obs_rates, "trans_demand_t"),
    inherits(periods, "periods_t"),
    inherits(trans_meta, "trans_meta_t"),
    "trans_meta needs an is_viable column, e.g. from trans_meta_v(db)" = {
      "is_viable" %in% names(trans_meta)
    },
    "must have at least 2 non-0 periods" = nrow(periods) > 2,
    "obs_rates must contain exactly one id_run" = {
      length(unique(obs_rates[["id_run"]])) == 1L
    },
    "obs_rates is empty" = nrow(obs_rates) > 0L
  )

  rates <-
    # like tidyr::complete obs_rates: all id_trans x observed periods x extrapolated periods
    obs_rates[
      data.table::CJ(
        id_trans = trans_meta[, id_trans],
        # the first period carries no rate
        id_period_observed = periods[id_period > 1 & is_extrapolated == FALSE, id_period],
        id_period = periods[is_extrapolated == TRUE, id_period],
        unique = TRUE
      ),
      .(id_trans, id_period_observed, id_period = i.id_period, rate),
      on = c("id_trans", id_period = "id_period_observed")
    ][
      # no row where the anterior class is empty: no transitions happened
      is.na(rate),
      rate := 0
    ][
      # there is an id_trans for non-persistence transitions
      trans_meta,
      .(
        id_trans,
        id_period_observed,
        id_period,
        id_lulc_anterior,
        id_lulc_posterior,
        is_viable,
        rate
      ),
      on = "id_trans",
      nomatch = NULL
    ][
      periods,
      observed_length_d := i.period_length_d,
      on = c(id_period_observed = "id_period")
    ][
      periods,
      period_length_d := i.period_length_d,
      on = "id_period"
    ][,
      rate := rescale_trans_rate(rate, observed_length_d[1L], period_length_d[1L]),
      by = .(id_lulc_anterior, id_period_observed, id_period)
    ]

  if (include_persistence) {
    # all the cells that did _not_ transition
    persistence <- rates[,
      .(
        rate = 1 - sum(rate),
        id_trans = NA_integer_,
        is_viable = TRUE,
        id_lulc_posterior = id_lulc_anterior
      ),
      by = .(id_lulc_anterior, id_period_observed, id_period)
    ]
    rates <- rbind(rates, persistence, use.names = TRUE, fill = TRUE)
  }

  bounds <-
    rates[,
      .(
        min_rate = min(rate),
        max_rate = max(rate),
        ref_rate = mean(rate)
      ),
      by = .(id_trans, id_lulc_anterior, id_lulc_posterior, id_period, is_viable)
    ][
      order(id_lulc_anterior, id_lulc_posterior, id_period)
    ]

  bounds
}

#' @describeIn trans_rate_inputs Rescale the transition rates out of one class between period
#' lengths. The share of the class that persists, `1 - sum(rate)`, compounds over time, so a
#' rate observed over 12 years is not comparable to one over 10. The rest of the class is
#' divided among the transitions in proportion to their rates, so that the rescaled rates and
#' the persistence still sum to 1.
#'
#' @param rate Numeric vector, the rates of all transitions out of one class in one period.
#' @param from_length,to_length Period lengths, in the same unit.
#' @return `rescale_trans_rate()` returns rates for a period of `to_length`.
#' @keywords internal
rescale_trans_rate <- function(rate, from_length, to_length) {
  outflow <- sum(rate)
  if (outflow == 0) {
    return(rate)
  }
  # rates of a class that changes entirely can sum to just above 1
  persistence <- max(0, 1 - outflow)
  rate / outflow * (1 - persistence^(to_length / from_length))
}

#' @describeIn trans_rate_inputs Normalize elicited trajectory shape labels.
#'
#' @param shapes A data.table with `id_lulc` and `shape`.
#' @return `canonical_shapes()` returns `shapes` with canonical labels, `NA` where unset.
#' @keywords internal
canonical_shapes <- function(shapes) {
  known <- c(
    "instant growth",
    "delayed growth",
    "constant change",
    "instant decline",
    "delayed decline"
  )
  stopifnot(
    "shapes needs columns id_lulc and shape" = all(c("id_lulc", "shape") %in% names(shapes))
  )

  canonical <- data.table::as.data.table(shapes)[,
    .(id_lulc, shape = tolower(trimws(as.character(shape))))
  ]
  canonical[shape %chin% c("", "na", "none"), shape := NA_character_]

  stopifnot(
    "unknown shape labels" = all(canonical[!is.na(shape), shape] %chin% known)
  )
  canonical
}
