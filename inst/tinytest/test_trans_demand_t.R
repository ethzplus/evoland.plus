library(tinytest)

# Test extrapolation. Periods of exactly equal length, which leap years would break: their rates
# are extrapolated as observed
periods <-
  data.table::data.table(
    id_period = 1:5,
    start_date = as.Date("2000-01-01") + 365 * 0:4,
    end_date = as.Date("2000-01-01") + 365 * 1:5 - 1,
    is_extrapolated = rep(c(FALSE, TRUE), c(3, 2))
  ) |>
  as_periods_t()

obs_rates <-
  data.table::rowwiseDT(
    id_run=, id_period=, id_trans=, rate=, n_anterior=, # nolint
    # a linear trend would reach 1.3 and 1.7
    0,       2,          1,         0.5,   10,
    0,       3,          1,         0.9,   10,
    # same anterior class as id_trans 1, together above 1 when extrapolated
    0,       2,          2,         0.4,   10,
    0,       3,          2,         0.1,   10,
    # another anterior class
    0,       2,          3,         0.1,   10,
    0,       3,          3,         0.2,   10,
    # left out of the regression: a single rate is carried forward
    0,       2,          4,         0,     10,
    0,       3,          4,         0.3,   10,
    # never happened
    0,       2,          5,         0,     10,
    0,       3,          5,         0,     10,
    # single observation of a whole class changing
    1,       2,          1,         1,     4
  )

trans_meta <- data.table::data.table(id_trans = 1:5, id_lulc_anterior = c(1L, 1L, 2L, 2L, 2L))

extrap_rates <- evoland.plus:::extrapolate_trans_rates(obs_rates, periods, trans_meta)

# the line through the logits of the rates observed in periods 2 and 3, at periods 4 and 5
mean_days <- as.numeric(periods[["mean_date"]])
logit_trend <- function(rate_2, rate_3) {
  slope <- (qlogis(rate_3) - qlogis(rate_2)) / (mean_days[3] - mean_days[2])
  plogis(qlogis(rate_2) + slope * (mean_days[4:5] - mean_days[2]))
}
outflow_1 <- logit_trend(0.5, 0.9) + logit_trend(0.4, 0.1)

expected_extrap_rates <-
  data.table::data.table(
    id_run = rep(c(0, 1), c(10, 2)),
    id_period = rep(4:5, 6),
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

# Constant annual rates, observed over 5 and 10 years, stay the same annual rates over 10 years
unequal_periods <-
  data.table::data.table(
    id_period = 1:4,
    start_date = as.Date("2000-01-01") + 365 * c(0, 5, 10, 25),
    end_date = as.Date("2000-01-01") + 365 * c(5, 10, 25, 30) - 1,
    is_extrapolated = c(FALSE, FALSE, FALSE, TRUE)
  ) |>
  as_periods_t()
constant_rates <-
  data.table::CJ(id_run = 0L, id_period = 2:4, id_trans = 1:2)[
    unequal_periods,
    # 1% of the class changes per year, 3 in 4 cells of it along transition 1
    rate := c(0.75, 0.25)[id_trans] * (1 - 0.99^(period_length_d / 365)),
    on = "id_period"
  ][, n_anterior := 1000]
expect_equal(
  evoland.plus:::extrapolate_trans_rates(
    constant_rates[id_period < 4L],
    unequal_periods,
    trans_meta[id_trans <= 2L]
  ),
  as_trans_demand_t(constant_rates[id_period == 4L, !"n_anterior"])
)
expect_error(
  as_trans_demand_t(list(id_run = 0, id_period = 1, id_trans = 1, rate = 1.1)),
  "not within \\[0, 1\\]"
)
