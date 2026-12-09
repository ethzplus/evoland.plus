#' Neighbor Predictors
#'
#' A *neighbor predictor* counts, around each coordinate point, the points of one land use
#' class within a distance interval, in the LULC data of the anterior period, e.g. "12 points
#' at 100 to 500 m are forest". The counts are not stored: they are computed wherever the
#' predictors are used ([pred_wide_train_v()], [pred_wide_predict_v()]), so they follow the
#' LULC data of every period a run allocates.
#'
#' A neighbor predictor is a row of [pred_meta_t] whose `neighbor_relation` holds
#' - `id_lulc`: the land use class counted;
#' - `distance_min`, `distance_max`: the bounds of the distance interval, in the unit of the
#'   coordinates.
#'
#' A point at euclidean distance `d` counts if `distance_min < d <= distance_max`, so distinct
#' points with the same coordinates are never counted, just as a point is not its own
#' neighbor. The points need not lie on a regular grid.
#'
#' Training counts on the same LULC data for every transition. An [evoland_db] object
#' therefore keeps the counts of each run and anterior period it has trained on, one integer
#' per coordinate point and neighbor predictor, until the next write to the database.
#'
#' @name neighbor_predictors
#' @param db An [evoland_db] instance
NULL

#' @describeIn neighbor_predictors Register in `pred_meta_t` one neighbor predictor per land
#' use class in `lulc_meta_t` and interval `(b_k, b_k+1]` between consecutive
#' `distance_breaks`, named e.g. `id_lulc_1_dist_100_500`. Predictors that exist already, by
#' name, keep their `id_pred`.
#' @param distance_breaks Increasing, non-negative numeric vector of at least two distances,
#'   in the unit of the coordinates
#' @export
add_predictor_neighbors <- function(db, distance_breaks = c(0, 100, 500, 1000)) {
  stopifnot(
    "distance_breaks must be at least two increasing, non-negative numbers" = {
      is.numeric(distance_breaks) &&
        length(distance_breaks) >= 2L &&
        all(is.finite(distance_breaks)) &&
        distance_breaks[[1L]] >= 0 &&
        !is.unsorted(distance_breaks, strictly = TRUE)
    }
  )

  n <- length(distance_breaks)
  # no scientific notation or padding in names
  label <- trimws(formatC(distance_breaks, format = "fg", digits = 15L))
  bands <- data.table::data.table(
    distance_min = distance_breaks[-n],
    distance_max = distance_breaks[-1L],
    label = paste(label[-n], label[-1L], sep = "_")
  )
  preds <- db$lulc_meta_t[, c(.(class_name = pretty_name), bands), keyby = id_lulc]

  # next_id() reserves the ids within the transaction, see there
  db$transaction({
    first_id_pred <- db$next_id("pred_meta_t", "id_pred", n = nrow(preds))[[1L]]
    # upserted on name, so predictors that exist already keep their id_pred
    db$pred_meta_t <-
      preds[, .(
        id_pred = first_id_pred - 1L + seq_len(.N),
        name = paste0("id_lulc_", id_lulc, "_dist_", label),
        pretty_name = paste0(
          "Count of ",
          class_name,
          " at a distance of ",
          sub("_", " to ", label, fixed = TRUE)
        ),
        description = "Number of neighbors by land use class and distance interval",
        orig_format = "land use data",
        sources = list(NULL),
        unit = "number of neighbors",
        data_type = "int",
        fill_value = "0",
        neighbor_relation = Map(
          list,
          id_lulc = id_lulc,
          distance_min = distance_min,
          distance_max = distance_max
        )
      )] |>
      as_pred_meta_t()
  })

  message(glue::glue("Added {nrow(preds)} neighbor predictor variables"))
  invisible(db)
}

#' @describeIn neighbor_predictors The counts of the neighbor predictors in the LULC data of a
#' period, in the shape of [pred_data_t]: for export, as they are not stored. A coordinate
#' point without a neighbor of the counted class in the interval has no row, its count is 0.
#' @param id_period Integer period ID of the LULC data to count in
#' @param id_run Integer, the run whose LULC data is counted, through its lineage
#' @export
neighbor_counts_v <- function(db, id_period, id_run = 0L) {
  stopifnot(
    "id_run must be a single integer" = is_scalar_integerish(id_run),
    "id_period must be a single integer" = is_scalar_integerish(id_period)
  )
  neighbors <- neighbor_pred_meta(db$pred_meta_t)
  if (nrow(neighbors) == 0L) {
    return(as_pred_data_t())
  }

  data.table::melt(
    count_neighbors(db, neighbors, id_period, id_run),
    id.vars = c("id_period", "id_coord"),
    variable.name = "id_pred",
    variable.factor = FALSE
  )[
    value > 0L,
    .(
      id_run = id_run,
      id_period,
      id_pred = as.integer(sub("id_pred_", "", id_pred, fixed = TRUE)),
      id_coord,
      value
    )
  ] |>
    as_pred_data_t()
}

# The neighbor predictors among `id_pred` in `pred_meta_t`, with their neighbor_relation as
# columns id_lulc, distance_min and distance_max
neighbor_pred_meta <- function(pred_meta_t, id_pred = pred_meta_t[["id_pred"]]) {
  pred_meta_t[
    id_pred %in% ids & lengths(neighbor_relation) > 0L,
    c(list(id_pred = id_pred), data.table::rbindlist(neighbor_relation)),
    env = list(ids = I(id_pred))
  ]
}

# The counts of the neighbor predictors `neighbors` (see neighbor_pred_meta()) in the LULC data
# of `id_period`, around the points `id_coord`, or around every point if NULL: a data.table
# with id_period, id_coord and an integer column `id_pred_<n>` per neighbor predictor
count_neighbors <- function(self, neighbors, id_period, id_run, id_coord = NULL) {
  points <- self$get_query(
    "select id_coord::integer as id_coord, lon::double as lon, lat::double as lat,
       id_lulc::integer as id_lulc
     from {self$get_read_expr('coords_t')}
       inner join {self$get_read_expr('lulc_data_t', id_run = id_run)} using (id_coord)
     where id_period = {id_period}"
  )
  origins <- if (is.null(id_coord)) {
    points
  } else {
    points[.(ids), on = "id_coord", env = list(ids = I(id_coord))]
  }
  origins[, .(id_period = as.integer(id_period), id_coord)][,
    paste0("id_pred_", neighbors[["id_pred"]]) := neighbor_counts_cpp(points, origins, neighbors)
  ][]
}

# The counts of every neighbor predictor around every point in the LULC data of `id_period`,
# see count_neighbors(). Training counts on the same LULC data for every transition, so they
# are kept in private$neighbor_counts until the catalog has a new snapshot.
cached_neighbor_counts <- function(self, private, id_period, id_run) {
  # within a transaction, the snapshot does not show whether lulc_data_t has changed
  if (private$in_transaction) {
    return(count_neighbors(self, neighbor_pred_meta(self$pred_meta_t), id_period, id_run))
  }
  snapshot <- self$get_query(
    "select max(snapshot_id) from ducklake_snapshots(dl_db)",
    as_atomic = TRUE
  )
  if (!identical(private$neighbor_counts[["snapshot"]], snapshot)) {
    private$neighbor_counts <- list(snapshot = snapshot)
  }
  key <- paste(id_run, id_period)
  private$neighbor_counts[[key]] <-
    private$neighbor_counts[[key]] %||%
    count_neighbors(self, neighbor_pred_meta(self$pred_meta_t), id_period, id_run)
}
