#' Dinamica EGO allocator
#'
#' @description
#' Allocation with [Dinamica EGO](https://dinamicaego.com/)'s expander and patcher
#' (`AllocateTransitions`), run as an external program, see the `install-dinamica` vignette.
#' Each period's inputs are written to a working directory: the anterior land use, one
#' probability raster per viable transition (the adjusted potentials), the cells to change per
#' transition, and the patch parameters from `alloc_params_t` (`mean_patch_size`,
#' `patch_size_variance`, `patch_elongation`). The elongation is converted to Dinamica's isometry
#' parameter by the curve in Mazy (2022), fig. 3.10.
#'
#' Dinamica works on the same demand in whole cells as the other allocators, see [allocate()].
#' `frac_expander` splits it into the cells the expander changes at the edges of existing patches
#' and those the patcher changes in new patches. The patcher also takes the cells the expander
#' could not place. The package computes this split itself, because Dinamica's own split rounds
#' both parts down and loses a cell.
#'
#' The demand of each transition is met unless transitions out of the same class compete for few
#' cells. Dinamica starts the patches of a transition from its cells of highest potential, ten times
#' as many as it changes. If other transitions have taken these cells, the transition falls short.
#'
#' A transition without a mean patch size, or with 0 or less, gets patches of one cell; one without
#' a variance, patches of exactly its mean size, as in [alloc_clumpy_spec()]. One without an
#' elongation gets an isometry of 1, the middle of Dinamica's range from 0 to 2; one without a
#' `frac_expander` changes in new patches only.
#'
#' [check_dinamica()] runs before anything is predicted or written.
#'
#' Dinamica draws its own random seed, so its realizations cannot be replayed (see
#' ethzplus/evoland.plus#104). DinamicaConsole cannot be given a seed value; its only seed
#' option, `-predefined-seed`, makes it use a built-in seed instead of a time-based one.
#' Together with running single-threaded (`-processors=1`, `-disable-parallel-functors`,
#' `-disable-parallel-map-load`, `-disable-parallel-steps`), it still does not make a run
#' reproducible: as of Dinamica 8.14.1, the same inputs give a different allocation on each
#' run. evoland.plus does not pass these options.
#'
#' @param work_dir Character or `NULL`; directory under which each period gets its own working
#'   directory, `run_<id_run>_period_<id_period_post>`. `NULL` (default) uses a temporary
#'   directory.
#' @param keep_intermediate Logical; keep the working directories after each period (default
#'   `FALSE`, remove them).
#'
#' @return An allocator specification for [allocate()].
#'
#' @references Mazy, 2022 (\url{https://theses.hal.science/tel-04382012v1}), Ch. 3.
#'
#' @include allocate.R util_dinamica.R
#' @export
alloc_dinamica_spec <- function(work_dir = NULL, keep_intermediate = FALSE) {
  stopifnot(
    "work_dir must be NULL or a single string" = is.null(work_dir) || is_scalar_character(work_dir),
    "keep_intermediate must be TRUE or FALSE" = is_scalar_logical(keep_intermediate)
  )
  args <- list(work_dir = work_dir, keep_intermediate = keep_intermediate)

  new_allocator_spec(
    name = "Dinamica EGO",
    args = args,
    one_period = function(ctx) alloc_dinamica_one_period(ctx, args),
    check = function() require_dinamica()
  )
}

alloc_dinamica_one_period <- function(ctx, args) {
  work_dir <- ensure_dir(
    if (is.null(args[["work_dir"]])) {
      tempfile("dinamica_")
    } else {
      file.path(args[["work_dir"]], glue::glue("run_{ctx$id_run}_period_{ctx$id_period_post}"))
    }
  )
  if (args[["keep_intermediate"]]) {
    message(glue::glue("  Dinamica working directory kept: {work_dir}"))
  } else {
    on.exit(unlink(work_dir, recursive = TRUE), add = TRUE)
  }

  write_dinamica_inputs(ctx, work_dir)

  run_alloc_dinamica(work_dir = work_dir, echo = FALSE, write_logfile = TRUE)

  posterior <- rast_to_grid(ctx$grid, terra::rast(file.path(work_dir, "posterior.tif")))
  posterior[ctx$anterior[, .(id_coord)], on = "id_coord"][
    !is.na(value),
    .(id_coord, id_lulc = as.integer(value))
  ]
}

#' Dinamica's isometry parameter for a mean patch elongation: linear interpolation of the curve in
#' Mazy (2022, https://theses.hal.science/tel-04382012v1), fig. 3.10. It falls from 2 (compact)
#' at an elongation of 0.17 or less to 0 (linear) at 0.34 or more.
#' @param elongation Numeric vector of elongation values
#' @param curve Data frame with columns `isometry` and `elongation` defining the mapping curve
#' @param clamp Logical, whether to clamp values outside the curve range to min/max or to return NA
#' @noRd
isometry_from_elongation <- function(
  elongation,
  curve = data.frame(
    # fmt: skip
    isometry =   c(0.0,  0.25,  0.5,   0.75,  1.0,   1.2,   1.5,   2.0),
    elongation = c(0.34, 0.334, 0.333, 0.328, 0.320, 0.172, 0.171, 0.17)
  ),
  clamp = TRUE
) {
  stopifnot(all(c("isometry", "elongation") %in% names(curve)))
  if (length(elongation) == 0L) {
    return(numeric())
  }
  if (all(is.na(elongation))) {
    return(rep(NA_real_, length(elongation)))
  }

  # Invert via interpolation isometry = f(elongation). For approx(), x must be increasing.
  # Since elongation is (approximately) decreasing with isometry, we sort by elongation.
  ord <- order(curve$elongation)
  e_x <- curve$elongation[ord]
  iso_y <- curve$isometry[ord]

  # Clamping behavior outside the observed e range
  rule <- if (clamp) 2 else 1 # 2 => clamp to endpoints, 1 => NA outside
  stats::approx(
    x = e_x,
    y = iso_y,
    xout = elongation,
    method = "linear",
    rule = rule,
    ties = "ordered"
  )$y
}

# Write the input files for one Dinamica allocation into work_dir: the cells to change by the
# expander and by the patcher, the patch parameters, the anterior land use and one probability
# map per viable transition. The tables and the probability maps follow the same order of
# transitions, which is how Dinamica matches them up.
write_dinamica_inputs <- function(ctx, work_dir) {
  # one row per viable transition, with its quota and patch parameters
  trans <-
    ctx$alloc_params[ctx$viable_trans[ctx$quota, on = "id_trans"], on = "id_trans"] |>
    fill_patch_size() |>
    data.table::setorder(id_lulc_anterior, id_lulc_posterior)

  # split here, because Dinamica's ModulateChangeMatrix rounds both parts down
  trans[, n_expander := as.integer(round(quota * data.table::fcoalesce(frac_expander, 0)))]
  trans[, .(`From*` = id_lulc_anterior, `To*` = id_lulc_posterior, Cells = n_expander)] |>
    data.table::fwrite(file.path(work_dir, "expander_changes.csv"))
  trans[, .(`From*` = id_lulc_anterior, `To*` = id_lulc_posterior, Cells = quota - n_expander)] |>
    data.table::fwrite(file.path(work_dir, "patcher_changes.csv"))

  trans[, .(
    `From*` = id_lulc_anterior,
    `To*` = id_lulc_posterior,
    Mean_Patch_Size = mean_patch_size,
    Patch_Size_Variance = patch_size_variance,
    Patch_Isometry = data.table::fcoalesce(isometry_from_elongation(patch_elongation), 1)
  )] |>
    data.table::fwrite(file.path(work_dir, "patcher_table.csv"))

  grid_to_rast(ctx$grid, ctx$anterior, "id_lulc") |>
    terra::writeRaster(
      file.path(work_dir, "anterior.tif"),
      overwrite = TRUE,
      datatype = "INT1U",
      NAflag = 255 # Dinamica cannot handle NaN
    )

  prob_map_dir <- ensure_dir(file.path(work_dir, "probability_map_dir"))
  for (i in seq_len(nrow(trans))) {
    grid_to_rast(ctx$grid, ctx$potentials[id_trans == trans[["id_trans"]][i]], "value") |>
      terra::writeRaster(
        # prefixed with 001, 002, ... so that the files sort like the tables on every
        # filesystem
        file.path(
          prob_map_dir,
          glue::glue("{sprintf('%03d', i)}_id_trans_{trans[['id_trans']][i]}.tif")
        ),
        overwrite = TRUE,
        NAflag = -999 # Dinamica cannot handle NaN
      )
  }

  invisible(work_dir)
}
