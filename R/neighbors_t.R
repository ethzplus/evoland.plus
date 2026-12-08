NEIGHBORS_T <- table_spec(
  "neighbors_t",
  columns = c(id_coord_origin = "int", id_coord_neighbor = "int", distance = "float"),
  optional_cols = c(distance_class = "factor"),
  descriptions = c(
    id_coord_origin = "Foreign key to [coords_t], the origin coordinate point",
    id_coord_neighbor = "Foreign key to [coords_t], the neighbor coordinate point",
    distance = "Distance between origin and neighbor, in the unit of the CRS",
    distance_class = "Distance band, if `distance_breaks` were given"
  ),
  key_cols = c("id_coord_origin", "id_coord_neighbor"),
  allow_extra_cols = FALSE
)

#' Create Neighbors Table
#'
#' Creates a `neighbors_t` table and validates that it matches the schema.
#'
#' @name neighbors_t
#' @include ducklake_db_utils.R
#'
#' @param x An object that can be passed to [data.table::setDT()]
#' @param ... Passed to [data.table::print.data.table()]
#'
#' @eval table_spec_rd(NEIGHBORS_T)
#' @export
as_neighbors_t <- function(x) {
  as_table_t(x, NEIGHBORS_T)
}

#' @describeIn neighbors_t Print a neighbors_t object
#' @param nrow Maximum number of rows to print
#' @export
print.neighbors_t <- function(x, nrow = 10, ...) {
  if (nrow(x) > 0) {
    total_pairs <- format(
      nrow(x),
      big.mark = "_",
      scientific = FALSE
    )

    extra_info <- ""
    if ("distance_class" %in% names(x)) {
      extra_info <- paste("Distance classes:", toString(levels(x[["distance_class"]])))
    }

    cat(glue::glue(
      "Neighbors Table\n",
      "Neighbor pairs: {total_pairs}\n",
      "{extra_info}\n\n"
    ))
  } else {
    cat("Neighbors Table (empty)\n")
  }
  NextMethod(nrow = nrow, ...)
  invisible(x)
}

#' @describeIn neighbors_t Compute neighbor relationships between coordinates
#' and store in `self$neighbors_t`. This uses a spatial hash map for efficiency
#' and can produce a very large table depending on max_distance. The table is never held in
#' memory as a whole: the neighbourhoods are computed and committed in chunks of complete
#' neighbourhoods (all neighbours of a set of origins), inside one transaction.
#' @param self An [evoland_db] object
#' @param max_distance Maximum distance to search for neighbors (in same units as
#' coordinates)
#' @param distance_breaks Optional numeric vector defining distance class boundaries.
#'   If NULL, no distance classification is performed.
#'   If provided, must have at least 2 elements defining interval breaks.
#' @param quiet If TRUE, suppress progress messages during neighbor computation
#' @param overwrite If FALSE and `neighbors_t` already exists, skip computation (default: FALSE)
#' @param chunksize Number of neighbour pairs per chunk; bounds the memory used while
#' computing and committing (default: 1e7, a few hundred MB)
set_neighbors <- function(
  self,
  max_distance = 1000,
  distance_breaks = c(0, 100, 500, 1000),
  overwrite = FALSE,
  quiet = FALSE,
  chunksize = 1e7
) {
  stopifnot(
    "max_distance must be a positive scalar numeric" = {
      is_scalar_numeric(max_distance) && max_distance > 0
    },
    "distance_breaks must be NULL or a numeric vector with at least 2 elements" = {
      is.null(distance_breaks) || (is.numeric(distance_breaks) && length(distance_breaks) >= 2L)
    }
  )
  if (!overwrite && "neighbors_t" %in% self$list_tables()) {
    message("neighbors_t already exists. Use overwrite = TRUE to recompute.")
    return(invisible(self))
  }

  coords_minimal <- self$coords_minimal

  # labels exactly as cut() makes them, assigned to the integer codes the C++ side computes
  class_labels <- if (!is.null(distance_breaks)) {
    levels(cut(numeric(0), breaks = distance_breaks, right = FALSE, include.lowest = TRUE))
  }

  # chunks hold disjoint sets of complete neighbourhoods of a table that is unique by
  # construction
  previous_warning_option <- options(evoland.plus.ducklake_db_append_warning = FALSE)
  on.exit(options(previous_warning_option), add = TRUE)

  n_chunks <- 0L
  commit_chunk <- function(chunk) {
    chunk <- data.table::as.data.table(chunk)
    if (!is.null(class_labels)) {
      chunk[, distance_class := factor(class_labels[distance_class], levels = class_labels)]
    }
    self$commit(
      as_neighbors_t(chunk),
      table_name = "neighbors_t",
      method = if (n_chunks == 0L) "overwrite" else "append"
    )
    n_chunks <<- n_chunks + 1L
    invisible(NULL)
  }

  # one transaction over all chunks: the overwrite goes first, so a failure
  # part-way through would otherwise leave a truncated neighbors_t behind --
  # which the guard above then takes for a complete one and skips
  self$transaction({
    n_neighbors <- distance_neighbors_chunked_cpp(
      coords_minimal,
      max_distance = max_distance,
      breaks = as.numeric(distance_breaks),
      chunk_rows = chunksize,
      callback = commit_chunk,
      quiet = quiet
    )
    if (n_chunks == 0L) {
      # no pairs within max_distance: still leave an (empty) table behind
      empty <- as_neighbors_t()
      if (!is.null(class_labels)) {
        empty[, distance_class := factor(character(0), levels = class_labels)]
      }
      self$commit(empty, table_name = "neighbors_t", method = "overwrite")
    }
  })

  message(glue::glue("Computed {n_neighbors} neighbor relationships in {n_chunks} chunk(s)"))
  invisible(self)
}

#' @describeIn neighbors_t Generates neighbor predictors based on neighbor land
#' use counts by distance class, e.g. "10 coordinate points within 200-500m are
#' of class forest": one predictor per land use class in `lulc_meta_t` and distance class in
#' `neighbors_t`. This writes only their metadata to `pred_meta_t`, with the counted class and
#' distance class in `neighbor_relation`. The counts are not stored: they are computed from
#' `neighbors_t` and the map of the anterior period wherever the predictors are used, so they
#' follow every map a run allocates. Use [neighbor_counts_v()] to export them.
#' @param self An evoland_db object
generate_neighbor_predictors <- function(self) {
  tables_present <- self$list_tables()
  stopifnot(
    "No neighbor data found. Run $set_neighbors() first." = {
      "neighbors_t" %in% tables_present
    },
    "No LULC metadata found. Add lulc_meta_t before generating neighbor predictors." = {
      "lulc_meta_t" %in% tables_present
    },
    "No predictor metadata found. Add pred_meta_t before generating neighbor predictors." = {
      "pred_meta_t" %in% tables_present
    },
    "neighbors_t does not have distance_class column.
    Run $set_neighbors() with distance_breaks" = {
      "distance_class" %in% names(self$fetch("neighbors_t", limit = 0L))
    }
  )

  neighbors_read_expr <- self$get_read_expr("neighbors_t")
  lulc_meta_read_expr <- self$get_read_expr("lulc_meta_t")

  # one transaction: the predictor ids are reserved against what pred_meta_t holds
  self$transaction({
    # Generate metadata rows based on all distinct distance class / id_lulc
    # permutations. The ids are reserved up front rather than taken from
    # max(id_pred) + 1: that is a read followed by a write, which DuckLake does
    # not treat as a conflict, so two processes generating predictors at once
    # would both keep the same maximum and write the same ids. See
    # `ducklake_db$next_id()`.
    n_permutations <- self$get_query(
      r"{
    select
      (select count(*) from {lulc_meta_read_expr})
      * (select count(distinct distance_class) from {neighbors_read_expr})
    }",
      as_atomic = TRUE
    )
    first_id_pred <- self$next_id("pred_meta_t", "id_pred", n = n_permutations)[[1L]]

    # predictors that exist already keep their id_pred: pred_meta_t is upserted on name
    self$pred_meta_t <-
      self$get_query(
        r"{
    with
      all_distance_classes as (select distinct distance_class from {neighbors_read_expr})
    select
      row_number() over () + {first_id_pred - 1L} as id_pred,
      concat('id_lulc_', l.id_lulc, '_dist_', c.distance_class) as name,
      concat(
        'Count of ', l.pretty_name,
        ' within distance class ', c.distance_class
        ) as pretty_name,
      'Number of neighbors by land use class and distance interval' as description,
      'land use data' as orig_format,
      cast(NULL as struct(url varchar, md5sum varchar)[]) as sources,
      'number of neighbors' as unit,
      'int' as data_type,
      cast(NULL as varchar[]) as factor_levels,
      0 as fill_value,
      map(
        ['id_lulc', 'distance_class'],
        [l.id_lulc::varchar, c.distance_class::varchar]
      ) as neighbor_relation
    from
      {lulc_meta_read_expr} l
    cross join
      all_distance_classes c
    }"
      ) |>
      convert_list_cols("neighbor_relation", kv_df_to_list) |>
      as_pred_meta_t()
  })

  message(glue::glue("Added {n_permutations} neighbor predictor variables"))

  invisible(self)
}

#' @describeIn neighbors_t The counts of the neighbor predictors on the map of a period, in the
#' shape of [pred_data_t]: for export, as they are not stored. Coordinates without a neighbor of
#' the counted class within the distance class have no row; their count is 0.
#' @param id_period Integer period ID of the map to count on
#' @param id_run Integer, the run whose map is counted, through its lineage
neighbor_counts_v <- function(self, id_period, id_run = 0L) {
  stopifnot(
    "id_run must be a single integer" = is_scalar_integerish(id_run),
    "id_period must be a single integer" = is_scalar_integerish(id_period)
  )

  self$get_query(
    r"{
    select
      {id_run}::integer as id_run,
      {id_period}::integer as id_period,
      p.id_pred,
      n.id_coord_origin as id_coord,
      count(*)::double as value
    from
      {self$get_read_expr("neighbors_t")} n
      inner join {self$get_read_expr("lulc_data_t", id_run = id_run)} m
        on m.id_coord = n.id_coord_neighbor
      -- other predictors have no neighbor_relation, and so never match
      inner join {self$get_read_expr("pred_meta_t")} p
        on p.neighbor_relation['id_lulc']::integer = m.id_lulc
        and p.neighbor_relation['distance_class'] = n.distance_class
    where
      m.id_period = {id_period}
    group by
      p.id_pred,
      n.id_coord_origin
    }"
  ) |>
    as_pred_data_t()
}
