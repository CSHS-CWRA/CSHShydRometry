# Residuals and plots of gaugings a curve was not fitted to.

fit <- rc_powerlaw(discharge, stage, data = thompson, variance = "prop")
# inside the gaugings, at their edge, and beyond them
at <- c(2, 8.3, 9.5)

test_that("a new gauging on a prediction limit has that percentile", {
  fits <- list(
    fit,
    rc_powerlaw(discharge, stage, data = thompson),
    rc_powerlaw(discharge, stage, data = thompson, variance = var_power()),
    rc_powerlaw_log(discharge, stage, data = thompson),
    rc_poly(discharge, stage, data = thompson),
    rc_powerlaw2(
      discharge,
      stage,
      data = thompson,
      variance = "prop",
      breakpoint_start = 2
    )
  )
  for (f in fits) {
    limits <- predict(f, new_stage = at, predlev = 0.9)
    percentile <- function(discharge) {
      residuals(
        f,
        type = "percentile",
        new_stage = at,
        new_discharge = discharge
      )
    }
    expect_equal(percentile(limits$pi_upr), rep(0.95, 3))
    expect_equal(percentile(limits$pi_lwr), rep(0.05, 3))
    expect_equal(percentile(limits$fit), rep(0.5, 3))
  }
})

test_that("new gaugings get each type of residual", {
  q <- c(500, 4000, 5000)
  curve <- predict(fit, new_stage = at)$fit
  new <- function(type) {
    residuals(fit, type = type, new_stage = at, new_discharge = q)
  }
  expect_equal(new("difference"), q - curve)
  expect_equal(new("percent"), 100 * (q - curve) / curve)
  # scaled by the prediction standard deviation, which is the scatter
  # and the curve's standard error together
  spread <- spread_at(fit, at)
  expect_equal(spread$prediction^2, spread$curve^2 + spread$scatter^2)
  expect_equal(spread$scatter, fit$rse * curve)
  expect_equal(new("scaled"), (q - curve) / spread$prediction)
  expect_equal(new("percentile"), pt(new("scaled"), df = 90))
  # the curve is less certain beyond the gaugings
  expect_gt(spread$curve[3] / curve[3], spread$curve[1] / curve[1])
})

test_that("fitted gaugings have percentiles from their scaled residuals", {
  expect_equal(
    residuals(fit, type = "percentile"),
    pt(residuals(fit, type = "scaled"), df = 90)
  )
})

test_that("a loess fit places new gaugings too", {
  smooth <- rc_loess(discharge, stage, data = thompson)
  expect_no_message(
    p <- residuals(
      smooth,
      type = "percentile",
      new_stage = c(2, 2),
      new_discharge = c(450, 600)
    )
  )
  expect_true(all(p > 0 & p < 1))
  expect_lt(p[1], p[2])
  expect_false(is.na(
    residuals(smooth, type = "percent", new_stage = 2, new_discharge = 500)
  ))
})

test_that("new gaugings need a stage and a discharge each", {
  expect_error(residuals(fit, new_stage = 2), "together")
  expect_error(residuals(fit, new_discharge = 500), "together")
  expect_error(residuals(fit, new_stage = 1:2, new_discharge = 500))
  expect_error(plot(fit, new_stage = 2), "together")
})

test_that("plot() draws new gaugings and makes room for them", {
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  for (what in c("curve", "difference", "scaled", "percent")) {
    expect_no_error(
      plot(
        fit,
        what = what,
        conflev = 0.95,
        predlev = 0.95,
        new_stage = c(2, 9.5),
        new_discharge = c(500, 5200)
      )
    )
  }
  plot(fit, new_stage = 9.5, new_discharge = 5200)
  usr <- graphics::par("usr")
  expect_gt(usr[2], 5200)
  expect_gt(usr[4], 9.5)
  # with no prediction limits, new gaugings are still drawn
  smooth <- rc_loess(discharge, stage, data = thompson)
  expect_no_error(suppressMessages(
    plot(smooth, what = "scaled", new_stage = 2, new_discharge = 500)
  ))
})
