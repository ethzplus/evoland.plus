library(tinytest)

# Test extrapolation
periods <-
  data.table::rowwiseDT(
    id_period=,  start_date=,  end_date=,   is_extrapolated=, # nolint
    0,          "2000-01-01", "2000-12-31", FALSE,
    1,          "2001-01-01", "2001-12-31", FALSE,
    2,          "2002-01-01", "2002-12-31", FALSE,
    3,          "2003-01-01", "2003-12-31", TRUE,
    4,          "2004-01-01", "2004-12-31", TRUE
  ) |>
  as_periods_t()

obs_rates <-
  data.table::rowwiseDT(
    id_run=, id_period=, id_trans=, rate=, n_anterior=, # nolint
    # a linear trend would reach 1.3 and 1.7
    0,       1,          1,         0.5,   10,
    0,       2,          1,         0.9,   10,
    # same anterior class as id_trans 1, together above 1 when extrapolated
    0,       1,          2,         0.4,   10,
    0,       2,          2,         0.1,   10,
    # another anterior class
    0,       1,          3,         0.1,   10,
    0,       2,          3,         0.2,   10,
    # left out of the regression: a single rate is carried forward
    0,       1,          4,         0,     10,
    0,       2,          4,         0.3,   10,
    # never happened
    0,       1,          5,         0,     10,
    0,       2,          5,         0,     10,
    # single observation of a whole class changing
    1,       1,          1,         1,     4
  )

trans_meta <- data.table::data.table(id_trans = 1:5, id_lulc_anterior = c(1L, 1L, 2L, 2L, 2L))

extrap_rates <- evoland.plus:::extrapolate_trans_rates(obs_rates, periods, trans_meta)

# the line through the logits of the rates observed in periods 1 and 2, at periods 3 and 4
mean_days <- as.numeric(periods[["mean_date"]])
logit_trend <- function(rate_1, rate_2) {
  slope <- (qlogis(rate_2) - qlogis(rate_1)) / (mean_days[3] - mean_days[2])
  plogis(qlogis(rate_1) + slope * (mean_days[4:5] - mean_days[2]))
}
outflow_1 <- logit_trend(0.5, 0.9) + logit_trend(0.4, 0.1)

expected_extrap_rates <-
  data.table::data.table(
    id_run = rep(c(0, 1), c(10, 2)),
    id_period = rep(3:4, 6),
    id_trans = c(rep(1:5, each = 2), 1, 1),
    rate = c(
      logit_trend(0.5, 0.9) / outflow_1,
      logit_trend(0.4, 0.1) / outflow_1,
      logit_trend(0.1, 0.2),
      rep(c(0.3, 0), each = 2),
      rep((4 + 0.5) / (4 + 1), 2)
    )
  ) |>
  as_trans_demand_t()

expect_true(all(outflow_1 > 1))
expect_equal(extrap_rates, expected_extrap_rates)
expect_error(
  as_trans_demand_t(list(id_run = 0, id_period = 1, id_trans = 1, rate = 1.1)),
  "not within \\[0, 1\\]"
)
