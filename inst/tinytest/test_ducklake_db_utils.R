library(tinytest)

# the attributes $commit() reads column roles from
SPEC_ATTRS <- c("key_cols", "alternate_key_cols", "map_cols", "partition_cols")
spec_attrs <- function(x) {
  lapply(stats::setNames(nm = SPEC_ATTRS), \(role) attr(x, role))
}

# ---- as_ducklake_db_t: minimal usage (defaults only) ----
x_min <- as_ducklake_db_t(data.frame(id = 1:3, val = letters[1:3]))
expect_equal(class(x_min), c("ducklake_db_t", "data.table", "data.frame"))
expect_null(unlist(spec_attrs(x_min)))

# validator error (false input) for minimal usage: mixed classes in list column
expect_error(
  as_ducklake_db_t(data.table::data.table(id = 1:2, bad_list = list(1L, "x"))),
  "must have the same class"
)

# ---- as_ducklake_db_t: class_name only ----
x_class <- as_ducklake_db_t(data.frame(id = 1:2), class_name = "demo_t")
expect_inherits(x_class, c("demo_t", "ducklake_db_t"))

# a non-atomic attribute is allowed; only committing drops it
x_class_list <- as_ducklake_db_t(data.frame(id = 1:2), class_name = "demo_t")
data.table::setattr(x_class_list, "list_attr", list(1))
expect_silent(evoland.plus:::validate(x_class_list))

# ---- as_ducklake_db_t: all optional attrs set ----
x_all <- as_ducklake_db_t(
  data.table::data.table(
    id = c("a", "b"),
    alt_id = c(10L, 20L),
    map_col = list(
      list(k = 1L),
      list(k = 2L)
    ),
    part = c("p1", "p2")
  ),
  class_name = "full_t",
  key_cols = "id",
  alternate_key_cols = "alt_id",
  map_cols = "map_col",
  partition_cols = "part"
)
expect_identical(class(x_all)[1], "full_t")
expect_identical(
  spec_attrs(x_all),
  list(
    key_cols = "id",
    alternate_key_cols = "alt_id",
    map_cols = "map_col",
    partition_cols = "part"
  )
)
expect_identical(data.table::key(x_all), "id")

# validator error (false input) for all-attrs case: invalid map_cols payload
expect_error(
  as_ducklake_db_t(
    data.table::data.table(
      id = c("a", "b"),
      alt_id = c(1L, 2L),
      map_col = list(
        list(k = 1L),
        list(2:4)
      ),
      part = c("p1", "p2")
    ),
    class_name = "full_t",
    key_cols = "id",
    alternate_key_cols = "alt_id",
    map_cols = "map_col",
    partition_cols = "part"
  ),
  "Column 'map_col' specified as map_cols must be a list of named lists with atomic values"
)

# ---- serialize_metadata / deserialize_metadata ----
expect_identical(
  evoland.plus:::serialize_metadata(list(existing = "keep", custom_attr = c("a", "b"))),
  'existing: "keep"\ncustom_attr: "a", "b"'
)
expect_identical(evoland.plus:::serialize_metadata(list()), "")

# values are type-converted, so numbers do not come back as strings
expect_identical(
  evoland.plus:::deserialize_metadata('existing: "keep"\nnum: "42"\nflag: "TRUE"'),
  list(existing = "keep", num = 42L, flag = TRUE)
)
expect_identical(evoland.plus:::deserialize_metadata(NA_character_), list())
expect_identical(evoland.plus:::deserialize_metadata(""), list())

# a metadata list survives the round-trip unchanged
roundtrip <- list(
  epsg = 2056L,
  resolution = 100.5,
  key_cols = c("id_run", "id_coord"),
  note = c('a "quoted", value', "b")
)
expect_identical(
  evoland.plus:::deserialize_metadata(evoland.plus:::serialize_metadata(roundtrip)),
  roundtrip
)

expect_error(evoland.plus:::serialize_metadata(list(`a b` = 1)), "keys must match")
expect_error(evoland.plus:::serialize_metadata(list(a = "x\ny")), "must not contain a newline")

# ---- convert_list_cols ----
x_conv <- data.table::data.table(map_col = list(list(a = 1, b = "x"), list(a = 2, b = "y")))
expect_identical(
  evoland.plus:::convert_list_cols(
    x_conv,
    cols = "map_col",
    fn = evoland.plus:::list_to_kv_df
  )[[1]][[1]],
  data.frame(key = c("a", "b"), value = c("1", "x"))
)
# a single row with a single key keeps its name
expect_identical(
  evoland.plus:::convert_list_cols(
    data.table::data.table(map_col = list(data.frame(key = "a", value = "1"))),
    cols = "map_col",
    fn = evoland.plus:::kv_df_to_list
  )[["map_col"]],
  list(list(a = 1L))
)

# ---- list_to_kv_df / kv_df_to_list ----
expect_identical(
  namedlist <- list(a = 1L, b = TRUE, c = "x", d = 5e-04),
  evoland.plus:::kv_df_to_list(evoland.plus:::list_to_kv_df(namedlist))
)
# numbers are written in full, not in scientific notation
expect_identical(
  evoland.plus:::list_to_kv_df(namedlist)[["value"]],
  c("1", "TRUE", "x", "0.0005")
)

# ---- create_table_binding: lexical body substitution ----
expect_match(
  evoland.plus:::create_table_binding("coords_t", mode = "append") |>
    body() |>
    deparse() |>
    paste(collapse = "\n"),
  'tbl <- "coords_t"(.|\n)*?md <- "append"',
  perl = TRUE
)

# ---- as_table_t, for every table_spec in EVOLAND_SCHEMA ----
for (spec in evoland.plus:::EVOLAND_SCHEMA) {
  as_fn <- get(paste0("as_", spec[["name"]]))
  # empty table (runs_t: the base run) with the declared columns, keys and inheritance
  empty <- as_fn()
  expect_equal(names(empty), names(spec[["columns"]]), info = spec[["name"]])
  expect_equal(class(empty)[1], spec[["name"]])
  roles <- stats::setNames(nm = c(SPEC_ATTRS, "inherit_by"))
  expect_equal(
    lapply(roles, \(role) attr(empty, role)),
    lapply(roles, \(role) spec[[role]]),
    info = spec[["name"]]
  )
  expect_stdout(print(empty), info = spec[["name"]])
  # a table derived with `[` keeps the class without the columns the summary reads
  expect_silent(utils::capture.output(print(empty[NA][, 1])), info = spec[["name"]])
  # integer columns given as doubles are cast back; a closed table rejects other columns
  doubled <- lapply(empty, \(col) if (is.integer(col)) as.double(col) else col)
  expect_identical(lapply(as_fn(doubled), class), lapply(empty, class), info = spec[["name"]])
  if (!spec[["allow_extra_cols"]]) {
    expect_error(
      as_fn(c(as.list(empty), note = list(character(0)))),
      paste0(spec[["name"]], " holds only .*drop note")
    )
  }
  # inherit_by is what get_evoland_db_read_expr() used to guess from the column names; for
  # trans_preds_t each (id_pred, id_trans) pair, on which deselection by is_selected relies
  guessed <- if ("id_run" %in% names(empty) && spec[["name"]] != "runs_t") {
    intersect(names(empty), c("id_period", "id_period_post", "id_trans", "id_pred"))
  }
  expect_true(setequal(spec[["inherit_by"]], guessed), info = spec[["name"]])
  expect_equal(is.null(spec[["inherit_by"]]), is.null(guessed), info = spec[["name"]])
}

# a missing declared column is added; a single model without cross-validation reads back (#152)
expect_equal(
  as_trans_models_t(list(id_run = 0L, id_trans = 1L, learner_id = "a"))[["crossval_predictions"]],
  list(NULL)
)
