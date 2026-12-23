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
    id_run=, id_period=, id_trans=, count=,      rate=, # nolint
    # a linear trend would reach 1.3 and 1.7
    0,       1,          1,         NA_integer_, 0.5,
    0,       2,          1,         NA_integer_, 0.9,
    # same anterior class as id_trans 1, together above 1 when extrapolated
    0,       1,          2,         NA_integer_, 0.4,
    0,       2,          2,         NA_integer_, 0.1,
    # another anterior class
    0,       1,          3,         NA_integer_, 0.1,
    0,       2,          3,         NA_integer_, 0.2,
    # single observation of a whole class changing
    1,       1,          1,         4L,          1
  ) |>
  as_trans_demand_t()

trans_meta <- data.table::data.table(id_trans = 1:3, id_lulc_anterior = c(1L, 1L, 2L))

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
    id_run = c(0, 0, 0, 0, 0, 0, 1, 1),
    id_period = c(3, 4, 3, 4, 3, 4, 3, 4),
    id_trans = c(1, 1, 2, 2, 3, 3, 1, 1),
    count = NA_integer_,
    rate = c(
      logit_trend(0.5, 0.9) / outflow_1,
      logit_trend(0.4, 0.1) / outflow_1,
      logit_trend(0.1, 0.2),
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
