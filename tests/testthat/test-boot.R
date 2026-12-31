set.seed(1)

# predict(method = "boot") for every kind of fit. The two-segment fit's
# bootstrap has its own tests, in test-twoseg-*.R.

# the gaugings with a reported uncertainty, for fits given `measurement_sd`
known <- thompson[!is.na(thompson$uncertainty_pct), ]
known$sd <- known$uncertainty_pct / 100 * known$discharge / 2
at <- c(1, 4, 7)
boot <- function(fit, ..., B = 30, type = "cases") {
  set.seed(1)
  suppressMessages(
    predict(
      fit,
      new_stage = at,
      method = method_boot(B = B, type = type),
      ...
    )
  )
}
delta <- function(fit, ...) {
  suppressMessages(predict(fit, new_stage = at, ...))
}
with_limits <- list(
  none = rc_powerlaw(discharge, stage, data = thompson, variance = "const"),
  prop = rc_powerlaw(discharge, stage, data = thompson, variance = "prop"),
  log = rc_powerlaw_log(discharge, stage, data = thompson),
  log_offset = rc_powerlaw_log(discharge, stage, data = thompson, offset = -1.4),
  poly = rc_poly(discharge, stage, data = thompson, degree = 3, variance = "prop"),
  known = rc_powerlaw(discharge, stage, data = known, measurement_sd = sd),
  poly_known = rc_poly(discharge, stage, data = known, measurement_sd = sd),
  loess = rc_loess(discharge, stage, data = thompson)
)

test_that("the bootstrap returns the same shape as the delta method", {
  for (f in with_limits) {
    b <- boot(f, conflev = 0.9, predlev = 0.9, include_pred_sd = TRUE)
    d <- delta(f, conflev = 0.9, predlev = 0.9, include_pred_sd = TRUE)
    expect_named(b, names(d))
    expect_equal(b$fit, d$fit)
    expect_equal(attr(b, "B_success"), 30)
    expect_true(all(b$ci_lwr < b$fit & b$fit < b$ci_upr))
    # no columns unless asked for
    expect_named(boot(f, B = 5), c("stage", "fit", "extrapolated"))
  }
})

test_that("bootstrap limits are close to the delta method's on Thompson", {
  # where the variance scheme describes the scatter, which "const" does
  # not, and there are gaugings enough, which those with a reported
  # uncertainty are not
  for (f in with_limits[c("prop", "log", "log_offset", "poly")]) {
    b <- boot(f, conflev = 0.9, predlev = 0.9, include_pred_sd = TRUE, B = 150)
    d <- delta(f, conflev = 0.9, predlev = 0.9, include_pred_sd = TRUE)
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
  b <- boot(with_limits$none, conflev = 0.9, B = 150)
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
  out <- boot(with_limits$prop, predlev = 0.9, include_pred_sd = TRUE)
  expect_equal(out$pred_sd, (out$pi_upr - out$fit) / quantile)
  # on the log scale the limits are lopsided, and pred_sd the lognormal's
  out <- boot(with_limits$log, predlev = 0.9, include_pred_sd = TRUE)
  expect_true(all(out$pi_upr - out$fit > out$fit - out$pi_lwr))
  log_sd <- log(out$pi_upr / out$fit) / qt(0.95, residual_df(with_limits$log))
  expect_equal(
    out$pred_sd,
    out$fit * exp(log_sd^2 / 2) * sqrt(expm1(log_sd^2))
  )
})

test_that("a loess fit has bootstrap prediction limits like any other", {
  out <- boot(
    with_limits$loess,
    conflev = 0.9,
    predlev = 0.9,
    include_pred_sd = TRUE,
    B = 10
  )
  expect_true(all(is.finite(out$ci_lwr)))
  expect_true(all(out$pi_lwr < out$ci_lwr & out$ci_upr < out$pi_upr))
  expect_true(all(out$pred_sd > 0))
})

test_that("a progress bar is shown only when asked for", {
  f <- with_limits$prop
  quiet <- method_boot(B = 3, progress = FALSE)
  expect_silent(predict(f, new_stage = 3, conflev = 0.9, method = quiet))
  shown <- capture.output(
    invisible(predict(
      f,
      new_stage = 3,
      conflev = 0.9,
      method = method_boot(B = 3, progress = TRUE)
    )),
    type = "message"
  )
  expect_match(paste(shown, collapse = ""), "100%")
  # not in a script or a report
  expect_false(rlang::with_interactive(method_boot()$progress, value = FALSE))
  expect_true(rlang::with_interactive(method_boot()$progress, value = TRUE))
})

test_that("the bootstrap is reproducible, and refits what was fitted", {
  f <- with_limits$log_offset
  expect_equal(boot(f, conflev = 0.9, B = 10), boot(f, conflev = 0.9, B = 10))
  # with the offset held, the curve is less uncertain than with it estimated
  free <- boot(with_limits$log, conflev = 0.9, B = 200)
  held <- boot(f, conflev = 0.9, B = 200)
  expect_true(all(held$ci_upr / held$ci_lwr < free$ci_upr / free$ci_lwr))
})

test_that("method_boot() holds the bootstrap's settings", {
  expect_s3_class(method_boot(), "rc_method")
  expect_equal(method_boot(B = 20)$B, 20L)
  expect_error(method_boot(B = 0))
  expect_error(method_boot(max_tries_factor = 0.5))
  expect_error(method_boot(type = "residuals"), "must be one of")
  expect_output(
    print(method_boot(B = 20, type = "parametric")),
    "20 resamples, drawn from the fitted model"
  )
  expect_output(print(method_delta()), "delta method")
  # strings are shorthand for the defaults
  expect_identical(resolve_method("boot"), method_boot())
  expect_identical(resolve_method("delta"), method_delta())
  f <- with_limits$prop
  expect_error(predict(f, new_stage = 3, method = 3), "method_delta")
  # the settings go in method_boot(), not beside it
  expect_error(
    predict(f, new_stage = 3, method = "boot", B = 50),
    class = "rlib_error_dots_nonempty"
  )
})

test_that("a parametric bootstrap draws discharges from the fitted model", {
  for (f in with_limits) {
    b <- boot(f, conflev = 0.9, type = "parametric")
    expect_equal(attr(b, "B_success"), 30)
    expect_true(all(b$ci_lwr < b$fit & b$fit < b$ci_upr))
  }
  f <- with_limits$prop
  par <- boot(f, conflev = 0.9, B = 150, type = "parametric")
  expect_equal(par, boot(f, conflev = 0.9, B = 150, type = "parametric"))
  # other resamples than those of the gaugings, and limits close to the
  # delta method's where the fitted model holds
  expect_false(isTRUE(all.equal(par, boot(f, conflev = 0.9, B = 150))))
  d <- delta(f, conflev = 0.9)
  ratio <- (par$ci_upr - par$ci_lwr) / (d$ci_upr - d$ci_lwr)
  expect_true(all(ratio > 0.7 & ratio < 1.4))
})

test_that("discharges drawn for a power law are never below zero", {
  set.seed(1)
  q <- draw_discharge(rep(1, 1000), rep(2, 1000), on_log = FALSE, positive = TRUE)
  expect_true(all(q >= 0))
  expect_gt(mean(q), 1)
  # no scatter leaves the curve, as at a gauging of no flow taken as exact
  q <- draw_discharge(c(0, 3), c(0, 0), on_log = FALSE, positive = TRUE)
  expect_equal(q, c(0, 3))
  # a polynomial can go below zero, and a draw about it can
  q <- draw_discharge(rep(-1, 100), rep(1, 100), on_log = FALSE, positive = FALSE)
  expect_true(any(q < 0))
  q <- draw_discharge(c(0, 10), c(0.1, 0.1), on_log = TRUE, positive = TRUE)
  expect_equal(q[1], 0)
  expect_gt(q[2], 0)
})

test_that("an exact gauging of no flow is in every parametric resample", {
  dry <- rbind(
    thompson[c("discharge", "stage")],
    tibble::tibble(discharge = 0, stage = -0.5)
  )
  fit <- rc_powerlaw(discharge, stage, data = dry)
  limits <- function(type) {
    set.seed(1)
    predict(
      fit,
      new_stage = -0.5,
      conflev = 0.9,
      method = method_boot(B = 40, type = type)
    )
  }
  # resampled with the rest, it is missing from some resamples
  expect_gt(limits("cases")$ci_upr, 0)
  expect_equal(limits("parametric")$ci_upr, 0)
})

test_that("the bootstrap keeps NA stages, and loess inside its gaugings", {
  out <- suppressMessages(predict(
    with_limits$prop,
    new_stage = c(2, NA, 6),
    conflev = 0.9,
    method = method_boot(B = 10)
  ))
  expect_equal(is.na(out$ci_lwr), c(FALSE, TRUE, FALSE))
  expect_equal(attr(out, "B_success"), 10)
  inside <- rc_loess(discharge, stage, data = thompson, extrapolate = FALSE)
  out <- boot(inside, conflev = 0.9, B = 20)
  expect_equal(attr(out, "B_success"), 20)
  expect_true(all(is.finite(out$ci_lwr)))
})
