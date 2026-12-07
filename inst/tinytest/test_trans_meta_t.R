library(tinytest)

db <- evoland_db$new(tempfile("evoland_trans_meta_"))

db$coords_t <- evoland.plus:::test_coords_t
db$periods_t <- evoland.plus:::test_periods_t
db$lulc_meta_t <- evoland.plus:::test_lulc_meta_t
db$lulc_data_t <- evoland.plus:::test_lulc_data_t

trans_meta <- create_trans_meta_t(db)

# the same counts and frequencies, computed in R from the observed transitions
transitions <- db$trans_v()
expected <-
  transitions[
    id_lulc_anterior != id_lulc_posterior,
    .(cardinality = .N),
    keyby = .(id_lulc_anterior, id_lulc_posterior)
  ][, `:=`(
    id_trans = seq_len(.N),
    frequency_rel = cardinality / sum(cardinality),
    frequency_abs = cardinality / nrow(transitions)
  )]
expect_true(nrow(trans_meta) > 1L)
expect_equal(
  as.data.frame(trans_meta[, .(id_trans, id_lulc_anterior, id_lulc_posterior, cardinality)]),
  as.data.frame(expected[, .(id_trans, id_lulc_anterior, id_lulc_posterior, cardinality)])
)
expect_equal(trans_meta[["frequency_rel"]], expected[["frequency_rel"]])
expect_equal(trans_meta[["frequency_abs"]], expected[["frequency_abs"]])
expect_equal(sum(trans_meta[["frequency_rel"]]), 1)

# id_trans is a key referenced from other tables, so it must depend only on the observed
# transitions: it numbers them in the order of their classes
expect_equal(
  trans_meta[["id_trans"]],
  trans_meta[order(id_lulc_anterior, id_lulc_posterior), id_trans]
)
expect_identical(create_trans_meta_t(db), trans_meta)

# viability is not part of the metadata, see create_trans_viability_t()
expect_false("is_viable" %in% names(trans_meta))
