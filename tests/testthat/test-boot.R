set.seed(1)

# predict(method = "boot") for every kind of fit. The two-segment fit's
# bootstrap has its own tests, in test-twoseg-*.R.

known <- thompson[!is.na(thompson$uncertainty_pct), ]
spec <- var_spec((known$uncertainty_pct / 100 * known$discharge / 2)^2)
at <- c(1, 4, 7)
boot <- function(fit, ..., B = 60) {
  set.seed(1)
  suppressMessages(
    predict(fit, new_stage = at, method = "boot", B = B, ...)
  )
}
delta <- function(fit, ...) {
  suppressMessages(predict(fit, new_stage = at, ...))
}
with_limits <- list(
  none = rc_powerlaw(discharge, stage, data = thompson),
  prop = rc_powerlaw(discharge, stage, data = thompson, variance = "prop"),
  log = rc_powerlaw_log(discharge, stage, data = thompson),
  log_offset = rc_powerlaw_log(discharge, stage, data = thompson, offset = -1.4),
  poly = rc_poly(discharge, stage, data = thompson, degree = 3, variance = "prop")
)
without_limits <- list(
  spec = rc_powerlaw(discharge, stage, data = known, variance = spec),
  poly_spec = rc_poly(discharge, stage, data = known, variance = spec),
  loess = rc_loess(discharge, stage, data = thompson)
)

test_that("the bootstrap returns the same shape as the delta method", {
  for (f in c(with_limits, without_limits)) {
    b <- boot(f, conflev = 0.9, predlev = 0.9, pred_sd = TRUE)
    d <- delta(f, conflev = 0.9, predlev = 0.9, pred_sd = TRUE)
    expect_named(b, names(d))
    expect_equal(b$fit, d$fit)
    expect_equal(attr(b, "B_success"), 60)
    expect_true(all(b$ci_lwr < b$fit & b$fit < b$ci_upr))
    # no columns unless asked for
    expect_named(boot(f, B = 5), c("stage", "fit"))
  }
})

test_that("bootstrap limits are close to the delta method's on Thompson", {
  # where the variance scheme describes the scatter, which "const" does not
  for (f in with_limits[-1]) {
    b <- boot(f, conflev = 0.9, predlev = 0.9, pred_sd = TRUE, B = 300)
    d <- delta(f, conflev = 0.9, predlev = 0.9, pred_sd = TRUE)
    # the curve's uncertainty, which is where the methods differ
    expect_equal(b$ci_upr - b$ci_lwr, d$ci_upr - d$ci_lwr, tolerance = 0.35)
    # a gauging's scatter dominates the prediction limits, and is shared
    expect_equal(b$pi_lwr, d$pi_lwr, tolerance = 0.01)
    expect_equal(b$pi_upr, d$pi_upr, tolerance = 0.01)
    expect_equal(b$pred_sd, d$pred_sd, tolerance = 0.02)
  }
})

test_that("bootstrap confidence limits do not lean on the variance scheme", {
  # Thompson's scatter grows with the flow. A constant variance puts the
  # delta method's limits too wide at low flows and too narrow at high
  # flows; the bootstrap's follow the gaugings, as the limits of the
  # proportional fit do.
  b <- boot(with_limits$none, conflev = 0.9, B = 300)
  d <- delta(with_limits$none, conflev = 0.9)
  ratio <- (b$ci_upr - b$ci_lwr) / (d$ci_upr - d$ci_lwr)
  expect_lt(ratio[1], 0.7)
  expect_gt(ratio[3], 1.4)
})

test_that("the scatter of a gauging is the delta method's", {
  fits <- c(
    with_limits,
    list(rc_powerlaw(discharge, stage, data = thompson, variance = "power"))
  )
  for (f in fits) {
    expect_equal(
      scatter_sd(f, predict(f, new_stage = at)$fit),
      spread_at(f, at)$scatter
    )
  }
})

test_that("pred_sd is the standard deviation behind bootstrap limits", {
  quantile <- qt(0.95, df = residual_df(with_limits$prop))
  out <- boot(with_limits$prop, predlev = 0.9, pred_sd = TRUE)
  expect_equal(out$pred_sd, (out$pi_upr - out$fit) / quantile)
  # on the log scale the limits are lopsided, and pred_sd the lognormal's
  out <- boot(with_limits$log, predlev = 0.9, pred_sd = TRUE)
  expect_true(all(out$pi_upr - out$fit > out$fit - out$pi_lwr))
  log_sd <- log(out$pi_upr / out$fit) / qt(0.95, residual_df(with_limits$log))
  expect_equal(
    out$pred_sd,
    out$fit * exp(log_sd^2 / 2) * sqrt(expm1(log_sd^2))
  )
})

test_that("fits with no prediction limits have none from the bootstrap", {
  for (f in without_limits) {
    out <- boot(f, conflev = 0.9, predlev = 0.9, pred_sd = TRUE, B = 10)
    expect_true(all(is.finite(out$ci_lwr)))
    expect_true(all(is.na(out$pi_lwr) & is.na(out$pred_sd)))
  }
})

test_that("the bootstrap is reproducible, and refits what was fitted", {
  f <- with_limits$log_offset
  expect_equal(boot(f, conflev = 0.9, B = 10), boot(f, conflev = 0.9, B = 10))
  # with the offset held, the curve is less uncertain than with it estimated
  free <- boot(with_limits$log, conflev = 0.9, B = 200)
  held <- boot(f, conflev = 0.9, B = 200)
  expect_true(all(held$ci_upr / held$ci_lwr < free$ci_upr / free$ci_lwr))
})

test_that("the bootstrap keeps NA stages, and loess inside its gaugings", {
  out <- suppressMessages(predict(
    with_limits$prop,
    new_stage = c(2, NA, 6),
    conflev = 0.9,
    method = "boot",
    B = 10
  ))
  expect_equal(is.na(out$ci_lwr), c(FALSE, TRUE, FALSE))
  expect_equal(attr(out, "B_success"), 10)
  inside <- rc_loess(discharge, stage, data = thompson, extrapolate = FALSE)
  out <- boot(inside, conflev = 0.9, B = 20)
  expect_equal(attr(out, "B_success"), 20)
  expect_true(all(is.finite(out$ci_lwr)))
})
