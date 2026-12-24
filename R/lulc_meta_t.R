LULC_META_T <- table_spec(
  "lulc_meta_t",
  columns = c(
    id_lulc = "int",
    name = "char",
    pretty_name = "char",
    description = "char",
    src_classes = "list"
  ),
  descriptions = c(
    id_lulc = "Unique ID for each land use class",
    name = "Concise name for use in code and queries, e.g. `forest_dense`",
    pretty_name = "Long name for plots and output, e.g. _Dense/Old Growth Forest_",
    description = "Long description / operationalization",
    src_classes = "List of the source class IDs that are aggregated into this class"
  ),
  key_cols = "name",
  alternate_key_cols = "id_lulc",
  list_types = c(src_classes = "integer[]")
)

#' Create LULC Metadata Table
#'
#' Create a `lulc_meta_t` table or rows thereof that meet the schema requirements. These
#' metadata describe the characteristics of land use classes.
#'
#' @name lulc_meta_t
#' @include ducklake_db_utils.R
#'
#' @param x A table of land use classes, or anything [data.table::as.data.table()] turns
#'   into one; or a named list of land use class specifications, each a list, numbered in
#'   their order, see examples.
#' @param ... For `as_lulc_meta_t()`, passed on to its methods; for `print()`, passed to
#'   [data.table::print.data.table]
#' @eval table_spec_rd(LULC_META_T)
#' @examples as_lulc_meta_t(list(
#'   forest = list(
#'     pretty_name = "Dense Forest",
#'     description = "Mature, dense forest cover",
#'     src_classes = c(1L, 2L)
#'   ),
#'   arable = list(
#'     pretty_name = "Arable land",
#'     description = "Non-permanent cropland",
#'     src_classes = 3:6
#'   )
#' ))
#' @export
as_lulc_meta_t <- function(x, ...) {
  UseMethod("as_lulc_meta_t")
}

#' @export
as_lulc_meta_t.default <- function(x, ...) {
  as_table_t(x, LULC_META_T)
}

#' @export
as_lulc_meta_t.list <- function(x, ...) {
  # a list of columns rather than of specifications, one list per element
  if (!all(vapply(x, is.list, logical(1)))) {
    return(NextMethod())
  }
  class_names <- names(x)
  stopifnot(
    "the class specification must be a non-empty list" = length(x) > 0L,
    "every class specification must be named" = !is.null(class_names) && all(class_names != "")
  )

  data.table::data.table(
    id_lulc = seq_along(class_names),
    name = class_names,
    pretty_name = mapply(
      function(cls, name) cls[["pretty_name"]] %||% name,
      x,
      class_names
    ),
    description = vapply(
      x,
      function(cls) cls[["description"]] %||% NA_character_,
      character(1)
    ),
    src_classes = lapply(
      pluck_wildcard(x, NA, "src_classes"),
      \(y) if (is.null(y)) integer(0) else as.integer(y)
    )
  ) |>
    as_lulc_meta_t()
}

#' @export
validate.lulc_meta_t <- function(x, ...) {
  NextMethod()

  stopifnot("name cannot be empty" = !any(x[["name"]] == ""))

  return(x)
}

#' @export
#' @describeIn lulc_meta_t Print an lulc_meta_t object, passing params to data.table print
#' @param nrow see [data.table::print.data.table]
print.lulc_meta_t <- function(x, nrow = 10, ...) {
  if (!has_spec_cols(x, LULC_META_T)) {
    return(NextMethod())
  }
  if (nrow(x) > 0) {
    cat(glue::glue(
      "LULC Metadata Table\n",
      "Number of classes: {nrow(x)}\n\n"
    ))
  } else {
    cat("LULC Metadata Table (empty)\n")
  }
  NextMethod(nrow = nrow, ...)
  invisible(x)
}
