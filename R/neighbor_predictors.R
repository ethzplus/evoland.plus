#' Neighbor Predictors
#'
#' A *neighbor predictor* counts the coordinate points of one land use class within a distance
#' interval around each coordinate point, on the map of the anterior period, e.g. "12 points
#' within 100 to 500 m are forest". The counts are not stored: they are computed wherever the
#' predictors are used ([pred_wide_train_v()], [pred_wide_predict_v()]), so they follow every
#' map a run allocates.
#'
#' A neighbor predictor is a row of [pred_meta_t] whose `neighbor_relation` holds
#' - `id_lulc`: the land use class counted;
#' - `distance_min`, `distance_max`: the bounds of the distance interval, in the unit of the
#'   coordinates.
#'
#' A point at euclidean distance `d` counts if `distance_min <= d <= distance_max`, so a point
#' lying exactly on a bound shared by two adjacent intervals counts in both. A point is never
#' its own neighbor, but distinct points with the same coordinates count each other. The points
#' need not lie on a regular grid.
#'
#' Training counts on the same maps for every transition. An [evoland_db] object therefore
#' keeps the counts of each run and anterior period it has trained on, one integer per
#' coordinate point and neighbor predictor, until the next write to the database.
#'
#' @name neighbor_predictors
#' @param self An [evoland_db] object
NULL

#' @describeIn neighbor_predictors Register in `pred_meta_t` one neighbor predictor per land
#' use class in `lulc_meta_t` and interval `[b_k, b_k+1]` between consecutive
#' `distance_breaks`, named e.g. `id_lulc_1_dist_100_500`. Predictors that exist already, by
#' name, keep their `id_pred`.
#' @param distance_breaks Increasing, non-negative numeric vector of at least two distances,
#'   in the unit of the coordinates
generate_neighbor_predictors <- function(self, distance_breaks = c(0, 100, 500, 1000)) {
  tables_present <- self$list_tables()
  stopifnot(
    "distance_breaks must be at least two increasing, non-negative numbers" = {
      is.numeric(distance_breaks) &&
        length(distance_breaks) >= 2L &&
        all(is.finite(distance_breaks)) &&
        distance_breaks[[1L]] >= 0 &&
        all(diff(distance_breaks) > 0)
    },
    "No LULC metadata found. Add lulc_meta_t before generating neighbor predictors." = {
      "lulc_meta_t" %in% tables_present
    },
    "No predictor metadata found. Add pred_meta_t before generating neighbor predictors." = {
      "pred_meta_t" %in% tables_present
    }
  )

  n_bands <- length(distance_breaks) - 1L
  # for the names: no scientific notation, no padding
  bound <- trimws(formatC(distance_breaks, format = "fg", digits = 15L))
  bands <- data.table::data.table(
    label = paste(bound[-(n_bands + 1L)], bound[-1L], sep = "_"),
    # in full precision: the bounds of predictors made from different breaks must match exactly
    distance_min = sprintf("%.17g", distance_breaks[-(n_bands + 1L)]),
    distance_max = sprintf("%.17g", distance_breaks[-1L])
  )
  lulc_meta <- self$lulc_meta_t[order(id_lulc)]
  preds <- cbind(
    lulc_meta[rep(seq_len(nrow(lulc_meta)), each = n_bands), .(id_lulc, pretty_name)],
    bands[rep(seq_len(n_bands), times = nrow(lulc_meta))]
  )

  # one transaction: the predictor ids are reserved against what pred_meta_t holds. They are
  # reserved up front rather than taken from max(id_pred) + 1: that is a read followed by a
  # write, which DuckLake does not treat as a conflict, so two processes generating predictors
  # at once would both keep the same maximum and write the same ids. See
  # `ducklake_db$next_id()`.
  self$transaction({
    first_id_pred <- self$next_id("pred_meta_t", "id_pred", n = nrow(preds))[[1L]]
    # predictors that exist already keep their id_pred: pred_meta_t is upserted on name
    self$pred_meta_t <-
      preds[, .(
        id_pred = first_id_pred + seq_len(.N) - 1L,
        name = paste0("id_lulc_", id_lulc, "_dist_", label),
        pretty_name = paste0(
          "Count of ",
          pretty_name,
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

  invisible(self)
}

#' @describeIn neighbor_predictors The counts of the neighbor predictors on the map of a period,
#' in the shape of [pred_data_t]: for export, as they are not stored. Every coordinate point
#' on the map is counted around; one without a neighbor of the counted class in the interval has
#' no row, its count is 0.
#' @param db An [evoland_db] instance
#' @param id_period Integer period ID of the map to count on
#' @param id_run Integer, the run whose map is counted, through its lineage
#' @export
neighbor_counts_v <- function(db, id_period, id_run = 0L) {
  stopifnot(
    "id_run must be a single integer" = is_scalar_integerish(id_run),
    "id_period must be a single integer" = is_scalar_integerish(id_period)
  )

  pred_meta_t <- db$pred_meta_t
  neighbors <- neighbor_pred_meta(pred_meta_t, pred_meta_t[["id_pred"]])
  if (nrow(neighbors) == 0L) {
    return(as_pred_data_t())
  }
  counts <- db$get_query(
    "select id_coord::integer as id_coord
     from {db$get_read_expr('lulc_data_t', id_run = id_run)}
     where id_period = {id_period}"
  )
  set_neighbor_counts(db, counts, neighbors, id_period, id_run)

  data.table::melt(
    counts,
    id.vars = "id_coord",
    variable.name = "id_pred",
    variable.factor = FALSE,
    value.name = "value"
  )[
    value > 0L
  ][,
    .(
      id_run = id_run,
      id_period = id_period,
      id_pred = as.integer(sub("^id_pred_", "", id_pred)),
      id_coord,
      value
    )
  ] |>
    as_pred_data_t()
}

# The neighbor predictors among `id_pred`, with their neighbor_relation as columns id_lulc,
# distance_min and distance_max
neighbor_pred_meta <- function(pred_meta_t, id_pred) {
  meta <- pred_meta_t[id_pred %in% ids, env = list(ids = I(id_pred))]
  relation <- meta[["neighbor_relation"]]
  is_neighbor <- !vapply(relation, \(r) is.null(r[["id_lulc"]]), logical(1L))
  relation <- relation[is_neighbor]
  field <- function(key, cast) vapply(relation, \(r) cast(r[[key]] %||% NA), cast(NA))
  neighbors <- data.table::data.table(
    id_pred = meta[["id_pred"]][is_neighbor],
    id_lulc = field("id_lulc", as.integer),
    distance_min = field("distance_min", as.numeric),
    distance_max = field("distance_max", as.numeric)
  )

  incomplete <- neighbors[is.na(distance_min) | is.na(distance_max)]
  if (nrow(incomplete) > 0L) {
    stop(
      glue::glue(
        "The neighbor_relation of neighbor predictors {toString(incomplete[['id_pred']])} has ",
        "no distance_min or distance_max: they were registered for neighbors_t, which is no ",
        "longer used. Delete them from pred_meta_t and trans_preds_t with $delete_from(), and ",
        "register new ones with $generate_neighbor_predictors(distance_breaks)."
      ),
      call. = FALSE
    )
  }
  stopifnot(
    "neighbor_relation must have 0 <= distance_min < distance_max" = with(
      neighbors,
      all(distance_min >= 0 & distance_min < distance_max)
    )
  )
  neighbors
}

# Count the neighbor predictors `neighbors` (see neighbor_pred_meta()) around the coordinates of
# `result`, on the map of `id_period`, into the integer columns `id_pred_<n>` of `result`, by
# reference. `id_period` is a single period, or one per row of `result`; each period is counted
# on its own map, once for all its rows. With `private`, the private fields of the evoland_db,
# the counts are cached there for later calls, see cached_neighbor_counts().
set_neighbor_counts <- function(self, result, neighbors, id_period, id_run, private = NULL) {
  if (nrow(neighbors) == 0L) {
    return(invisible(result))
  }
  cols <- paste0("id_pred_", neighbors[["id_pred"]])
  data.table::set(result, j = cols, value = rep(list(NA_integer_), length(cols)))
  # within a transaction, the catalog's snapshot does not tell whether the maps changed
  use_cache <- !is.null(private) && !private$in_transaction

  for (period in unique(id_period)) {
    rows <- if (length(id_period) == 1L) seq_len(nrow(result)) else which(id_period == period)
    if (!use_cache) {
      count_neighbors(self, result, neighbors, period, id_run, rows)
      next
    }
    counts <- cached_neighbor_counts(self, private, period, id_run, result[["id_coord"]][rows])
    for (col in cols) {
      data.table::set(result, i = rows, j = col, value = counts[[col]])
    }
  }
  invisible(result)
}

# The counts of every neighbor predictor in pred_meta_t on the map of `id_period` around the
# coordinates `id_coord`, in that order. Training reads the same maps for each transition, so
# the counts are kept in `private$neighbor_counts` and only coordinates not counted before are
# counted; the cache is dropped as soon as the catalog has a new snapshot. It holds at most one
# integer per coordinate point, map and neighbor predictor.
cached_neighbor_counts <- function(self, private, id_period, id_run, id_coord) {
  snapshot <- self$get_query(
    "select max(snapshot_id) from ducklake_snapshots(dl_db)",
    as_atomic = TRUE
  )
  if (!identical(private$neighbor_counts[["snapshot"]], snapshot)) {
    pred_meta_t <- self$pred_meta_t
    private$neighbor_counts <- list(
      snapshot = snapshot,
      neighbors = neighbor_pred_meta(pred_meta_t, pred_meta_t[["id_pred"]]),
      maps = list()
    )
  }
  key <- paste(id_run, id_period)
  counts <- private$neighbor_counts[["maps"]][[key]]
  missing <- setdiff(id_coord, counts[["id_coord"]])
  if (length(missing) > 0L) {
    new_counts <- data.table::data.table(id_coord = missing)
    count_neighbors(
      self,
      new_counts,
      private$neighbor_counts[["neighbors"]],
      id_period,
      id_run,
      rows = seq_along(missing)
    )
    counts <- data.table::setkeyv(rbind(counts, new_counts), "id_coord")
    private$neighbor_counts[["maps"]][[key]] <- counts
  }
  counts[.(ids), on = "id_coord", env = list(ids = I(id_coord))]
}

# Count the neighbor predictors `neighbors` on the map of `id_period` around the coordinates of
# `result[rows]`, into the rows `rows` of its integer columns `id_pred_<n>`, which are created if
# missing
count_neighbors <- function(self, result, neighbors, id_period, id_run, rows) {
  cols <- paste0("id_pred_", neighbors[["id_pred"]])
  new_cols <- setdiff(cols, names(result))
  if (length(new_cols) > 0L) {
    data.table::set(result, j = new_cols, value = rep(list(NA_integer_), length(new_cols)))
  }
  map <- self$get_query(
    "select c.id_coord::integer as id_coord, c.lon::double as lon, c.lat::double as lat,
       m.id_lulc::integer as id_lulc
     from {self$get_read_expr('coords_t')} c
       inner join {self$get_read_expr('lulc_data_t', id_run = id_run)} m using (id_coord)
     where m.id_period = {id_period}"
  )
  # the C++ side writes the counts into the columns of result in place, without a copy
  neighbor_counts_cpp(
    map,
    origin_id_coord = result[["id_coord"]][rows],
    rows = rows,
    relations = neighbors,
    out = lapply(cols, \(col) result[[col]])
  )
  invisible(result)
}
