#' Synthetic land use with a known change process
#'
#' @description
#' Simulates a square landscape and its land use over several periods, driven by a stated
#' change process. It is meant for tutorials, examples and tests: unlike real data or random
#' noise, the change has a signal a model can learn, and the process that generated it is
#' known.
#'
#' There are four classes: 1 forest, 2 arable land, 3 urban areas, 4 a lake that never
#' changes. Two latent drivers shape both the initial land use and its change:
#'
#' - `accessibility`, high towards the west and south, plus a smooth random field;
#' - `site_quality`, high towards the north and east, plus a smooth random field.
#'
#' In the initial land use, urban land clusters where accessibility is high, the lake sits in a
#' random patch, arable land takes the better sites and forest the rest. Each later
#' period applies four transitions, whose per-period probabilities depend on the drivers and
#' on the share of each class in the 5 x 5 cell neighborhood:
#'
#' | transition       | logit of the per-period probability                                    |
#' | ---------------- | ---------------------------------------------------------------------- |
#' | arable -> urban  | -5.5 + 7 * share_urban + 3 * accessibility                             |
#' | forest -> urban  | -7 + 6 * share_urban + 3 * accessibility                               |
#' | forest -> arable | -5 + 4 * site_quality + 3 * share_arable                               |
#' | arable -> forest | -6 + 4 * (1 - site_quality) * (1 - accessibility) + 3 * share_forest   |
#'
#' A cell undergoes at most one transition per period; the transitions are drawn in the
#' order of the table. A third, `random_nuisance` field has no influence on the change; it is
#' returned as a predictor a model should learn to ignore.
#'
#' Arable land, with its higher economic input and output, is cleared on good sites and
#' abandoned to forest on poor, remote ones. All random draws go through R's random
#' number generator, so [set.seed()] makes a landscape reproducible.
#'
#' The grid lies at the origin of Web Mercator (EPSG:3857) by default: a coordinate system
#' that belongs to no country, with coordinates that start near zero and, at the equator,
#' units of true meters.
#'
#' @param n_periods Integer, the number of periods: the initial land use and `n_periods - 1`
#'   steps of the process.
#' @param n_cells Integer, cells per side of the square grid.
#' @param resolution Numeric, cell size in the units of `crs`.
#' @param xmin,ymin Numeric, the grid's lower left corner in the units of `crs`.
#' @param crs Character, the grid's coordinate reference system, passed to [terra::rast()]
#'
#' @return A list of two [terra::SpatRaster]s on the same grid and a [data.table::data.table()]:
#'   - `lulc`: one layer per period, named `id_period=1`, `id_period=2`, ..., holding the
#'     class of each cell;
#'   - `drivers`: the layers `accessibility`, `site_quality` and `random_nuisance`, in
#'     \[0, 1\];
#'   - `probabilities`: the true probability of every transition a cell could make, for scoring
#'     potentials and simulated land use against the process instead of one outcome of it. One
#'     row per period, cell and transition:
#'     - `id_period`: the period the transition leads to, from 2 on
#'     - `cell`: 1-based cell number in the rasters, see [terra::cellFromXY()]
#'     - `id_lulc_anterior`, `id_lulc_posterior`: the classes before and after
#'     - `probability`: the probability the land use of `id_period` was drawn with. A cell keeps
#'       its class with 1 minus the sum of its probabilities. Urban and lake cells never change
#'       and have no rows.
#'
#' @examples
#' set.seed(1)
#' landscape <- synthetic_landscape(n_periods = 3, n_cells = 30)
#' terra::plot(landscape$lulc, nc = 3)
#' terra::plot(landscape$drivers, nc = 3)
#'
#' @export
synthetic_landscape <- function(
  n_periods = 3L,
  n_cells = 30L,
  resolution = 100,
  xmin = 0,
  ymin = 0,
  crs = "EPSG:3857"
) {
  stopifnot(
    "n_periods must be a positive integer" = is_scalar_integerish(n_periods) && n_periods >= 1,
    "n_cells must be an integer of at least 5" = is_scalar_integerish(n_cells) && n_cells >= 5,
    "resolution must be a positive number" = is_scalar_numeric(resolution) && resolution > 0
  )

  template <- terra::rast(
    crs = crs,
    extent = terra::ext(
      xmin,
      xmin + n_cells * resolution,
      ymin,
      ymin + n_cells * resolution
    ),
    resolution = resolution
  )

  drivers <- synthetic_drivers(template)
  maps <- list(synthetic_initial_map(template, drivers))
  # the first period follows no step, so that a single one leaves the empty table
  probabilities <- list(data.table::data.table(
    id_period = integer(),
    cell = integer(),
    id_lulc_anterior = integer(),
    id_lulc_posterior = integer(),
    probability = numeric()
  ))
  # not 2:n_periods, which counts down for a single period
  for (i in seq_len(n_periods)[-1L]) {
    step <- synthetic_probabilities(maps[[i - 1L]], drivers)
    maps[[i]] <- synthetic_step(maps[[i - 1L]], step)
    probabilities[[i]] <- step[, .(
      id_period = i,
      cell,
      id_lulc_anterior,
      id_lulc_posterior,
      probability
    )]
  }

  list(
    lulc = stats::setNames(terra::rast(maps), paste0("id_period=", seq_len(n_periods))),
    drivers = stats::setNames(
      terra::rast(drivers),
      c("accessibility", "site_quality", "random_nuisance")
    ),
    probabilities = data.table::rbindlist(probabilities)
  )
}

scale01 <- function(x) {
  range <- terra::global(x, c("min", "max"), na.rm = TRUE)
  (x - range[1, 1]) / (range[1, 2] - range[1, 1])
}

smooth_field <- function(template, w) {
  terra::setValues(template, stats::rnorm(terra::ncell(template))) |>
    terra::focal(w = w, fun = mean, na.rm = TRUE) |>
    scale01()
}

synthetic_drivers <- function(template) {
  xy <- terra::crds(template, df = TRUE)
  x_grad <- terra::setValues(template, (xy$x - min(xy$x)) / (max(xy$x) - min(xy$x)))
  y_grad <- terra::setValues(template, (xy$y - min(xy$y)) / (max(xy$y) - min(xy$y)))

  list(
    accessibility = scale01(
      0.55 * (1 - x_grad) + 0.25 * (1 - y_grad) + 0.20 * smooth_field(template, w = 9)
    ),
    site_quality = scale01(
      0.50 * y_grad + 0.35 * smooth_field(template, w = 5) + 0.15 * x_grad
    ),
    random_nuisance = smooth_field(template, w = 3)
  )
}

synthetic_initial_map <- function(template, drivers) {
  quantile_of <- function(x, p) stats::quantile(terra::values(x), p, na.rm = TRUE)
  urban_score <- scale01(0.7 * drivers$accessibility + 0.3 * smooth_field(template, w = 3))
  lake_score <- smooth_field(template, w = 7)
  arable_score <- scale01(0.6 * smooth_field(template, w = 5) + 0.4 * drivers$site_quality)

  terra::ifel(
    urban_score > quantile_of(urban_score, 0.88),
    3,
    terra::ifel(
      lake_score > quantile_of(lake_score, 0.97),
      4,
      terra::ifel(arable_score > quantile_of(arable_score, 0.55), 2, 1)
    )
  )
}

# The probability of each transition a cell of `map` could make in the next period, in the order
# the transitions are drawn. `lower` is the sum of the probabilities before it in the same cell;
# a probability is capped at what they leave.
synthetic_probabilities <- function(map, drivers) {
  share <- function(class) terra::focal(map == class, w = 5, fun = mean, na.rm = TRUE)
  acc <- drivers[["accessibility"]]
  sq <- drivers[["site_quality"]]
  anterior <- terra::values(map, mat = FALSE)

  transition <- function(from, to, logit) {
    cell <- which(anterior == from)
    data.table::data.table(
      cell = cell,
      id_lulc_anterior = from,
      id_lulc_posterior = to,
      probability = stats::plogis(terra::values(logit, mat = FALSE)[cell])
    )
  }

  list(
    transition(2L, 3L, -5.5 + 7 * share(3) + 3 * acc),
    transition(1L, 3L, -7 + 6 * share(3) + 3 * acc),
    transition(1L, 2L, -5 + 4 * sq + 3 * share(2)),
    transition(2L, 1L, -6 + 4 * (1 - sq) * (1 - acc) + 3 * share(1))
  ) |>
    data.table::rbindlist() |>
    _[,
      lower := pmin(1, cumsum(c(0, probability[-.N]))),
      by = cell
    ][,
      probability := pmin(probability, 1 - lower)
    ]
}

# One period of the process: a single uniform draw per cell is compared against the
# cumulative probabilities of its class's transitions, so a cell changes at most once
synthetic_step <- function(map, probabilities) {
  posterior <- terra::values(map, mat = FALSE)
  draw <- stats::runif(length(posterior))
  changes <- probabilities[draw[cell] >= lower & draw[cell] < lower + probability]
  posterior[changes[["cell"]]] <- changes[["id_lulc_posterior"]]
  terra::setValues(map, posterior)
}
