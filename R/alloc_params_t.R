ALLOC_PARAMS_T <- table_spec(
  "alloc_params_t",
  columns = c(
    id_run = "int",
    id_trans = "int",
    mean_patch_size = "float",
    patch_size_variance = "float",
    patch_elongation = "float",
    frac_expander = "float"
  ),
  descriptions = c(
    id_run = "Foreign key to [runs_t]",
    id_trans = "Foreign key to [trans_meta_t]",
    mean_patch_size = paste(
      "Mean area of new patches (in cell units); a patch is a set of cells connected by",
      "their edges (rook adjacency)"
    ),
    patch_size_variance = "Variance of patch area (in cell units)",
    patch_elongation = paste(
      "Mean patch elongation, `1 - sqrt(lambda_2 / lambda_1)` from the eigenvalues of the",
      "patch's covariance, from 0 (isometric) to 1 (linear); the raw shape summary from",
      "`calculate_class_stats_cpp()`"
    ),
    frac_expander = paste(
      "Fraction of transition cells that touch a patch of the posterior class from before the",
      "transition, by an edge or a corner, in \\[0, 1\\]; the others form new patches"
    )
  ),
  key_cols = c("id_run", "id_trans"),
  inherit_by = "id_trans"
)

#' Create Allocation Parameters Table
#'
#' Creates an alloc_params_t table for storing allocation parameters for each
#' transition and run. `as_alloc_params_t()` coerces `x` to an `alloc_params_t`, or returns an
#' empty one if `x` is missing.
#'
#' @name alloc_params_t
#' @include ducklake_db_utils.R
#'
#' @param x A list or data.frame coercible to a data.table
#'
#' @eval table_spec_rd(ALLOC_PARAMS_T)
#' @export
as_alloc_params_t <- function(x) {
  as_table_t(x, ALLOC_PARAMS_T)
}

#' @export
#' @describeIn alloc_params_t Print a alloc_params_t object, passing params to data.table print
#' @param nrow see [data.table::print.data.table]
#' @param ... passed to [data.table::print.data.table]
print.alloc_params_t <- function(x, nrow = 10, ...) {
  if (!has_spec_cols(x, ALLOC_PARAMS_T)) {
    return(NextMethod())
  }
  if (nrow(x) > 0) {
    n_trans <- data.table::uniqueN(x[["id_trans"]])

    cat(glue::glue(
      "Allocation Parameters Table\n",
      "Rows: {nrow(x)}\n",
      "Transitions: {n_trans}\n\n"
    ))
  } else {
    cat("Allocation Parameters Table (empty)\n")
  }
  NextMethod(nrow = nrow, ...)
  invisible(x)
}

#' @describeIn alloc_params_t
#' Compute allocation parameters for a single transition and period pair.
#' This is an internal function used by `derive_alloc_params_t`.
#'
#' @param lulc_ant SpatRast with LULC data for the anterior (earlier) period
#' @param lulc_post SpatRast with LULC data for the posterior (later) period
#' @param id_lulc_ant Integer ID of the anterior LULC class
#' @param id_lulc_post Integer ID of the posterior LULC class
#'
#' @return A named list with allocation parameters:
#'   - mean_patch_size: Mean area of patches (cell units)
#'   - patch_size_variance: Variance of patch area (cell units)
#'   - patch_elongation: Mean patch elongation (raw, range 0–1)
#'   - frac_expander: Fraction of transition cells adjacent to old patches in \[0, 1\]
#'
#' @noRd
compute_alloc_params_single <- function(
  lulc_ant,
  lulc_post,
  id_lulc_ant,
  id_lulc_post
) {
  stopifnot(
    # rasters rebuilt from coords_t carry floating point noise in their resolution
    "cells must be square" = isTRUE(all.equal(terra::res(lulc_ant)[1], terra::res(lulc_ant)[2]))
  )
  # Create binary raster of transition cells (anterior class -> posterior class)
  # 1 = cells that transitioned from id_lulc_ant to id_lulc_post
  # 0 or NA = all other cells
  trans_cells <- (lulc_ant == id_lulc_ant) & (lulc_post == id_lulc_post)
  trans_cells[trans_cells == 0] <- NA

  # Count total transition cells
  n_trans_cells <-
    terra::global(trans_cells, "sum", na.rm = TRUE)[1, 1] |>
    as.integer()

  if (is.na(n_trans_cells) || n_trans_cells == 0) {
    # nothing to estimate from; NA keeps this period out of the average over the periods
    return(list(
      mean_patch_size = NA_real_,
      patch_size_variance = NA_real_,
      patch_elongation = NA_real_,
      frac_expander = NA_real_
    ))
  }

  # For each cell, count the neighbors that were already id_lulc_post. Transition cells count as 0,
  # not NA: a cell surrounded by them would have no count, and the new patch a hole
  neighbor_count <- terra::focal(
    lulc_ant == id_lulc_post,
    w = matrix(1, nrow = 3, ncol = 3), # 3x3 window (8-neighborhood)
    fun = "sum",
    na.rm = TRUE
  )

  # Classify transition cells as expanders or patchers
  # Expander: has at least 1 neighbor that was already the posterior class
  # Patcher: has 0 neighbors that were already the posterior class
  is_expander <- (trans_cells == 1) & (neighbor_count >= 1)
  is_patcher <- (trans_cells == 1) & (neighbor_count == 0)
  is_patcher[is_patcher == 0] <- NA # ignore expanders in calculate_class_stats_cpp

  n_expanders <-
    terra::global(is_expander, "sum", na.rm = TRUE)[1, 1] |>
    as.numeric()

  # Assuming square cells: get properties/shape of new patches
  trans_patch_stats <-
    is_patcher |>
    as.matrix(wide = TRUE) |>
    # cellsize = 1 because we want the patch characteristics in cell edge units
    # patches by rook adjacency, as the CLUMPY patch grower builds and separates them (Mazy
    # 2022, App. 3.I.2); by queen adjacency, patches touching by a corner would count as one
    calculate_class_stats_cpp(cellsize = 1, directions = 4L)

  list(
    mean_patch_size = trans_patch_stats$patch_area_mean[1],
    patch_size_variance = trans_patch_stats$patch_area_variance[1],
    patch_elongation = trans_patch_stats$patch_elongation_mean[1],
    frac_expander = n_expanders / n_trans_cells
  )
}

# Fill in missing patch sizes, by reference, in a table of transitions joined with
# alloc_params_t: a transition without a mean patch size, or with 0 or less, changes single cells;
# one observed as a single patch (no variance) has patches of exactly its mean size.
fill_patch_size <- function(transitions) {
  transitions[
    is.na(mean_patch_size) | mean_patch_size <= 0,
    `:=`(mean_patch_size = 1, patch_size_variance = 0)
  ][
    is.na(patch_size_variance),
    patch_size_variance := 0
  ]
}

#' @describeIn alloc_params_t Estimate allocation parameters for each viable transition from
#' the observed periods, averaged across period pairs, and return them for `id_run`. A
#' transition's average leaves out the period pairs in which it was not observed; a transition
#' observed in none of them gets `NA` for all parameters, which [alloc_clumpy_spec()] and
#' [alloc_dinamica_spec()] replace with defaults.
#' Only the best estimate is returned: how to perturb it, e.g. to probe the sensitivity of an
#' allocation to patch geometry, is left to the caller, who writes the perturbed sets onto
#' runs of their own.
#' @param db An [evoland_db] instance
#' @param id_period_post Optional integer vector of posterior period IDs; only the period
#'   pairs ending in these periods are estimated from, e.g. to hold out the last observed
#'   transition for a backcast. `NULL` (default) uses every observed pair.
#' @param id_run Integer; the run whose land use the parameters are estimated from, through
#'   its lineage, and whose `id_run` they carry.
#' @export
derive_alloc_params_t <- function(db, id_period_post = NULL, id_run = 0L) {
  stopifnot(
    "id_run must be a single integer" = is_scalar_integerish(id_run),
    "id_period_post must be integerish or NULL" = {
      is.null(id_period_post) || is_integerish(id_period_post)
    }
  )

  # Get observed periods (not extrapolated, and > 1 since we need period - 1)
  periods <- if (is.null(id_period_post)) {
    db$periods_t[is_extrapolated == FALSE & id_period > 1]
  } else {
    db$periods_t[is_extrapolated == FALSE & id_period > 1 & id_period %in% id_period_post]
  }
  viable_trans <- viable_trans_meta(db, id_run = id_run)

  # validate DB inputs
  stopifnot(
    "No viable transitions found in trans_meta_t" = nrow(viable_trans) > 0L,
    "No observed periods with id_period > 1 found in periods_t" = nrow(periods) > 0L
  )

  raw_results <- list()

  message(glue::glue(
    "Computing allocation parameters for {nrow(viable_trans)} transitions ",
    "across {nrow(periods)} periods..."
  ))

  # Step 1: Compute parameters for all transition-period pairs
  for (i in seq_len(nrow(periods))) {
    period_post <- periods[i][["id_period"]]
    period_ant <- period_post - 1L

    message(glue::glue("  Processing period {period_ant} -> {period_post}"))

    # Get LULC data as rasters for both periods
    lulc_rast <-
      db$fetch(
        "lulc_data_t",
        where = db$interpolate_sql("id_period in ({c(period_ant, period_post)*})"),
        id_run = id_run
      ) |>
      as_lulc_data_t() |>
      # layers by period only: the two periods may be stored under different runs of the lineage
      terra::rast(coords = db$coords_minimal, value_col = "id_lulc", layer_cols = "id_period")

    # Loop over transitions
    for (j in seq_len(nrow(viable_trans))) {
      trans <- viable_trans[j]
      id_trans <- trans[["id_trans"]]

      # Compute allocation parameters
      alloc_params <- tryCatch(
        {
          stopifnot("Need data for at least 2 periods" = length(names(lulc_rast)) > 1L)
          compute_alloc_params_single(
            lulc_ant = lulc_rast[[paste0("id_period_", period_ant)]],
            lulc_post = lulc_rast[[paste0("id_period_", period_post)]],
            id_lulc_ant = trans[["id_lulc_anterior"]],
            id_lulc_post = trans[["id_lulc_posterior"]]
          )
        },
        error = function(e) {
          warning(
            glue::glue(
              "Failed to compute allocation parameters for id_trans={id_trans}, ",
              "id_period={period_post}: {e$message}"
            ),
            call. = FALSE
          )
          NULL
        }
      )

      if (!is.null(alloc_params)) {
        raw_results[[length(raw_results) + 1]] <- data.table::data.table(
          id_trans = id_trans,
          id_period = period_post,
          mean_patch_size = alloc_params$mean_patch_size,
          patch_size_variance = alloc_params$patch_size_variance,
          patch_elongation = alloc_params$patch_elongation,
          frac_expander = alloc_params$frac_expander
        )
      }
    }
  }

  if (length(raw_results) == 0L) {
    stop("No allocation parameters could be computed")
  }

  # Convert to data.table
  raw_dt <- data.table::rbindlist(raw_results)

  # Step 2: Aggregate parameters across periods (mean) for each transition
  message("Aggregating parameters across periods...")

  # fmt: skip
  mean_na <- function(x) {m <- mean(x, na.rm = TRUE); ifelse(is.nan(m), NA_real_, m)}

  agg_dt <- raw_dt[,
    .(
      mean_patch_size = mean_na(mean_patch_size),
      patch_size_variance = mean_na(patch_size_variance),
      patch_elongation = mean_na(patch_elongation),
      frac_expander = mean_na(frac_expander)
    ),
    by = id_trans
  ]

  # `id_run` would be the column inside `[`
  run <- as.integer(id_run)
  results_dt <- as_alloc_params_t(agg_dt[, id_run := run])

  message(glue::glue(
    "Computed allocation parameters for {nrow(results_dt)} transitions (id_run={run})"
  ))

  results_dt
}
