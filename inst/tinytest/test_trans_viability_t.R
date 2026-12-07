library(tinytest)

overrides <- data.table::data.table(id_run = 1L, id_trans = 1:2, is_viable = c(FALSE, TRUE))
expect_stdout(print(as_trans_viability_t(overrides)), "allowed: 1, disallowed: 1")

# an override says either way; NA would fall through to the default unnoticed
expect_error(
  as_trans_viability_t(list(id_run = 1L, id_trans = 1L, is_viable = NA)),
  "is_viable must be TRUE or FALSE"
)
