# Test default constructor: the base run, without a seed or a branching period
x <- data.table::data.table(
  id_run = 0L,
  parent_id_run = NA_integer_,
  description = "Base",
  rng_seed = NA_integer_,
  id_period_eval_start = NA_integer_
)

data.table::setattr(x, "class", c("runs_t", "ducklake_db_t", "data.table", "data.frame"))
data.table::setattr(x, "key_cols", "id_run")
data.table::setkeyv(x, "id_run")
expect_equal(as_runs_t(), x)


# Missing id_run 0 (Base)
expect_error(
  as_runs_t(data.frame(
    id_run = 1L,
    parent_id_run = 0L,
    description = "No Base"
  )),
  "all parent_id_run must be in id_run or NA"
)

# Duplicate id_run
expect_error(
  as_runs_t(
    bad_dupe <- data.frame(
      id_run = c(0L, 0L),
      parent_id_run = c(NA_integer_, NA_integer_),
      description = c("Base", "Duplicate")
    )
  ),
  "Duplicates found"
)

# Test Lineage Logic (get_lineage)

# Setup a hierarchy table
# genealogy 0 -> 1 -> 2
hier_runs <- as_runs_t(list(
  id_run = c(0L, 1L, 2L),
  parent_id_run = c(NA_integer_, 0L, 1L),
  description = c("Base", "Child", "Grandchild")
))

# Lineage for Base, Child, and Grandchild
expect_equal(evoland.plus:::get_lineage(hier_runs, 0L), 0L)
expect_equal(evoland.plus:::get_lineage(hier_runs, 1L), 1:0)
expect_equal(evoland.plus:::get_lineage(hier_runs, 2L), 2:0)

# error for non-existent id_run
expect_error(
  evoland.plus:::get_lineage(hier_runs, 999L),
  pattern = "Requested run \\(id_run = 999\\) not found in runs_t"
)

# Broken chain (parent doesn't exist)
expect_error(
  as_runs_t(list(
    id_run = c(0L, 2L),
    parent_id_run = c(NA_integer_, 1L), # Parent 1 is missing
    description = c("Base", "Orphan")
  )),
  "all parent_id_run must be in id_run or NA"
)

# Cyclic lineage (1 <- 2 <- 1), which get_lineage() would follow forever
expect_error(
  as_runs_t(list(
    id_run = 0:2,
    parent_id_run = c(NA_integer_, 2L, 1L),
    description = c("Base", "Cycle", "Cycle")
  )),
  "runs_t lineage has a cycle through id_run 1, 2"
)
