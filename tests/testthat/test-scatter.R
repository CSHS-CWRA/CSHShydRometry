set.seed(1)

# Measurement uncertainty beside estimated scatter, and var_linear(), in
# the least-squares fits.

sauze <- function() {
  testthat::skip_if_not_installed("RBaM")
  RBaM::SauzeGaugings
}

test_that("measurement uncertainty is an argument, and schemes do not add", {
  expect_error(var_const() + var_prop())
  expect_false(exists("var_spec", asNamespace("CSHShydRometry")))
  kept <- rep(TRUE, 3)
  v <- resolve_variance("prop", kept, "x", measurement_sd = 1:3)
  expect_s3_class(v, "rc_variance")
  expect_equal(v$type, "sum")
  expect_equal(v$values, (1:3)^2)
  expect_equal(scatter_shape(v), "prop")
  expect_output(
    print(v),
    "measurement uncertainty given for 3 gaugings, plus scatter"
  )
  # with none given, the scheme is as it was
  expect_equal(resolve_variance("prop", kept, "x")$type, "prop")
  expect_equal(resolve_variance("prop", kept, "x", measurement_sd = 0)$type, "prop")
  # the power's fit takes no known variances
  expect_error(
    rc_powerlaw(
      discharge,
      stage,
      data = thompson,
      measurement_sd = 5,
      variance = var_power()
    ),
    "measurement_sd"
  )
  expect_error(
    rc_powerlaw(discharge, stage, data = thompson, measurement_sd = -1)
  )
  expect_error(
    rc_powerlaw(discharge, stage, data = thompson, measurement_sd = 1:2),
    "measurement_sd"
  )
})

test_that("with nothing known, the scatter is the classical fit's", {
  for (scheme in c("const", "prop")) {
    classic <- rc_powerlaw(discharge, stage, data = thompson, variance = scheme)
    # left at 0, the fit is the classical one
    expect_equal(
      coef(rc_powerlaw(
        discharge,
        stage,
        data = thompson,
        measurement_sd = 0,
        variance = scheme
      )),
      coef(classic)
    )
    added <- rc_powerlaw(
      discharge,
      stage,
      data = thompson,
      measurement_sd = 1e-6,
      variance = scheme
    )
    expect_equal(added$variance$type, "sum")
    expect_equal(coef(added), coef(classic), tolerance = 1e-5)
    # the estimated scatter is the residual standard error
    expect_equal(max(added$variance$scatter_sd), classic$rse, tolerance = 1e-4)
    at <- c(1, 3, 6)
    expect_equal(
      predict(added, new_stage = at, conflev = 0.9, predlev = 0.9, include_pred_sd = TRUE),
      predict(classic, new_stage = at, conflev = 0.9, predlev = 0.9, include_pred_sd = TRUE),
      tolerance = 1e-4
    )
  }
})

test_that("every fitting function takes measurement_sd, with limits", {
  d <- sauze()
  fitters <- list(rc_powerlaw, rc_poly, rc_loess, rc_powerlaw2)
  for (fitter in fitters) {
    fit <- fitter(Q, H, data = d, measurement_sd = uQ)
    expect_true(fit$irls$converged)
    expect_equal(fit$variance$scatter_sd[["g1"]], 0)
    expect_gt(fit$variance$scatter_sd[["g2"]], 0)
    # the uncertainties are kept with the gaugings, and to refit with
    expect_equal(fit$gaugings$measurement_sd, d$uQ)
    expect_equal(fit$settings$variance$type, "sum")
    expect_null(fit$settings$variance$scatter_sd)
    p <- predict(fit, new_stage = c(1, NA, 3), conflev = 0.95, predlev = 0.95, include_pred_sd = TRUE)
    expect_named(p, c("stage", "fit", "ci_lwr", "ci_upr", "pi_lwr", "pi_upr", "pred_sd", "extrapolated"))
    expect_true(all(is.na(p[2, -1])))
    ok <- p[-2, ]
    # prediction limits exist, and lie outside the confidence limits
    expect_true(all(ok$pi_lwr < ok$ci_lwr & ok$ci_upr < ok$pi_upr))
    # each gauging's variance is its own plus the scatter's
    expect_equal(
      1 / fit$weights_used,
      d$uQ^2 + scatter_at(fit$variance$scatter_sd, fitted(fit))^2,
      tolerance = 1e-4
    )
    expect_equal(length(residuals(fit, type = "scaled")), nrow(d))
    expect_output(print(fit), "each gauging's measurement_sd")
  }
})

test_that("one value, or none for some gaugings, is taken", {
  d <- sauze()
  every <- rc_powerlaw(Q, H, data = d, measurement_sd = 5)
  expect_equal(every$gaugings$measurement_sd, rep(5, nrow(d)))
  u <- d$uQ
  u[1:5] <- 0
  some <- rc_powerlaw(Q, H, data = d, measurement_sd = u)
  expect_true(some$irls$converged)
  expect_equal(some$gaugings$measurement_sd, u)
  # an expression in the data, as for the gaugings themselves
  half <- rc_powerlaw(Q, H, data = d, measurement_sd = uQ / 2)
  expect_equal(half$gaugings$measurement_sd, d$uQ / 2)
})

test_that("gaugings that scatter less than reported estimate no scatter", {
  d <- sauze()
  fit <- rc_powerlaw2(
    Q,
    H,
    data = d,
    breakpoint_start = 1,
    measurement_sd = 5 * uQ,
    variance = var_const()
  )
  expect_lt(fit$variance$scatter_sd[["g1"]], 0.01 * mean(d$uQ))
  # and the reported variances are taken as they are, not rescaled
  expect_equal(fit$rse, 1)
  expect_equal(1 / fit$weights_used, (5 * d$uQ)^2, tolerance = 1e-3)
})

test_that("var_linear() estimates both parts, with measurement_sd or not", {
  d <- sauze()
  alone <- rc_powerlaw2(Q, H, data = d, variance = "linear")
  expect_equal(alone$settings$variance$type, "linear")
  expect_true(all(alone$variance$scatter_sd >= 0))
  expect_output(print(alone$variance), "linear in the flow \\(estimated")
  added <- rc_powerlaw2(
    Q,
    H,
    data = d,
    measurement_sd = uQ,
    variance = var_linear()
  )
  # knowing part of the variance leaves less to estimate
  expect_lt(
    scatter_at(added$variance$scatter_sd, 500),
    scatter_at(alone$variance$scatter_sd, 500)
  )
})

test_that("measurement_sd follows the gaugings that are kept", {
  d <- sauze()
  d$Q[3] <- NA
  d$uQ[5] <- NA
  expect_error(
    rc_powerlaw(Q, H, data = d, measurement_sd = uQ),
    "2 of 38 gaugings have a missing value .*measurement_sd.*: 1"
  )
  expect_message(
    fit <- rc_powerlaw(
      Q,
      H,
      data = d,
      na_action = "drop",
      measurement_sd = uQ
    ),
    "Fitted without 2 of 38 gaugings"
  )
  expect_equal(nrow(fit$gaugings), nrow(d) - 2)
  expect_equal(fit$gaugings$measurement_sd, d$uQ[-c(3, 5)])
  expect_equal(fit$settings$variance$values, d$uQ[-c(3, 5)]^2)
})

test_that("the bootstrap refits with the gaugings' measurement_sd", {
  d <- sauze()
  fit <- rc_powerlaw(Q, H, data = d, measurement_sd = uQ)
  b <- predict(fit, new_stage = c(1, 3), conflev = 0.9, predlev = 0.9, method = method_boot(B = 8))
  expect_equal(attr(b, "B_success"), 8)
  expect_true(all(b$pi_lwr < b$ci_lwr & b$ci_upr < b$pi_upr))
})

test_that("a new gauging's measurement uncertainty adds to the prediction", {
  d <- sauze()
  at <- c(1, NA, 3, 6)
  m <- c(12, 11, 13, 10)
  fits <- list(
    rc_powerlaw(Q, H, data = d, measurement_sd = uQ),
    rc_poly(Q, H, data = d, measurement_sd = uQ),
    rc_loess(Q, H, data = d, measurement_sd = uQ),
    rc_powerlaw2(Q, H, data = d, measurement_sd = uQ, breakpoint_start = 1),
    # and fits told nothing of their gaugings' uncertainty
    rc_powerlaw(Q, H, data = d),
    rc_powerlaw(Q, H, data = d, variance = "const"),
    rc_powerlaw(Q, H, data = d, variance = "power")
  )
  same <- c("stage", "fit", "ci_lwr", "ci_upr", "extrapolated")
  for (fit in fits) {
    ask <- function(...) {
      predict(
        fit,
        at,
        conflev = 0.9,
        predlev = 0.9,
        include_pred_sd = TRUE,
        ...
      )
    }
    true <- ask()
    gauging <- ask(new_measurement_sd = m)
    # the curve and its confidence limits are as they were
    expect_equal(gauging[same], true[same])
    # variances add
    expect_equal(gauging$pred_sd, sqrt(true$pred_sd^2 + m^2))
    q <- stats::qt(0.95, residual_df(fit))
    expect_equal((gauging$pi_upr - gauging$fit) / q, gauging$pred_sd)
    expect_equal((gauging$fit - gauging$pi_lwr) / q, gauging$pred_sd)
    # one value does for every stage
    expect_equal(ask(new_measurement_sd = 12)[1, ], gauging[1, ])
    # and nothing changes unless limits or pred_sd are asked for
    expect_equal(predict(fit, at, new_measurement_sd = m), predict(fit, at))
  }
  fit <- fits[[1]]
  expect_error(
    predict(fit, at, predlev = 0.9, new_measurement_sd = 1:2),
    "new_measurement_sd"
  )
  expect_error(predict(fit, at, predlev = 0.9, new_measurement_sd = -1))
  expect_error(predict(fit, predlev = 0.9, new_measurement_sd = c(1, 2)))
  # an uncertainty that is missing gives limits that are
  p <- predict(
    fit,
    c(1, 3),
    predlev = 0.9,
    include_pred_sd = TRUE,
    new_measurement_sd = c(NA, 5)
  )
  expect_equal(is.na(p$pi_lwr), c(TRUE, FALSE))
  expect_equal(is.na(p$pred_sd), c(TRUE, FALSE))
  # the bootstrap's limits widen the same way
  boot <- function(...) {
    set.seed(2)
    predict(
      fit,
      c(1, 3),
      predlev = 0.9,
      include_pred_sd = TRUE,
      method = method_boot(B = 8),
      ...
    )
  }
  expect_equal(
    boot(new_measurement_sd = 12)$pred_sd,
    sqrt(boot()$pred_sd^2 + 12^2)
  )
})

test_that("new_measurement_sd is taken to the log scale for a log fit", {
  d <- sauze()
  fit <- rc_powerlaw_log(Q, H, data = d)
  at <- c(1, 3, 6)
  m <- c(12, 11, 13)
  true <- predict(fit, at, predlev = 0.9, include_pred_sd = TRUE)
  gauging <- predict(
    fit,
    at,
    predlev = 0.9,
    include_pred_sd = TRUE,
    new_measurement_sd = m
  )
  q <- stats::qt(0.95, residual_df(fit))
  expect_equal(
    log(gauging$pi_upr / gauging$fit) / q,
    sqrt((log(true$pi_upr / true$fit) / q)^2 + (m / true$fit)^2)
  )
  # the limits stay even about the curve on the log scale
  expect_equal(gauging$pi_lwr * gauging$pi_upr, gauging$fit^2)
  # in discharge, the variances add exactly
  expect_equal(gauging$pred_sd, sqrt(true$pred_sd^2 + m^2))
})

test_that("below the offset, a gauging scatters by its measurement too", {
  for (scheme in c("const", "prop")) {
    fit <- rc_powerlaw(discharge, stage, data = thompson, variance = scheme)
    below <- offset_of(fit) - 1
    p <- predict(
      fit,
      below,
      predlev = 0.9,
      include_pred_sd = TRUE,
      new_measurement_sd = 4
    )
    expect_equal(p$fit, 0)
    expect_equal(p$pred_sd, sqrt(scatter_sd(fit, 0)^2 + 4^2))
    expect_equal(p$pi_upr, stats::qt(0.95, residual_df(fit)) * p$pred_sd)
    expect_equal(p$pi_lwr, -p$pi_upr)
  }
})

test_that("arguments about new gaugings can name columns of new_data", {
  d <- sauze()
  fit <- rc_powerlaw(Q, H, data = d, measurement_sd = uQ)
  new <- tibble::tibble(h = c(1, 3), q = c(80, 700), u = c(12, 11))
  expect_equal(
    predict(fit, h, new_data = new, predlev = 0.9, new_measurement_sd = u),
    predict(fit, new$h, predlev = 0.9, new_measurement_sd = new$u)
  )
  expect_equal(
    predict(fit, h + 1, new_data = new),
    predict(fit, new$h + 1)
  )
  for (type in c("difference", "scaled", "percent", "percentile")) {
    expect_equal(
      residuals(
        fit,
        type = type,
        new_data = new,
        new_stage = h,
        new_discharge = q,
        new_measurement_sd = u
      ),
      residuals(
        fit,
        type = type,
        new_stage = new$h,
        new_discharge = new$q,
        new_measurement_sd = new$u
      )
    )
  }
  expect_error(predict(fit, h, new_data = "not a data frame"))
  expect_error(predict(fit, h))
})

test_that("residuals of new gaugings allow for their measurement", {
  d <- sauze()
  fit <- rc_powerlaw(Q, H, data = d, measurement_sd = uQ)
  h <- c(1, 3)
  q <- c(80, 700)
  u <- c(12, 11)
  resid <- function(type, ...) {
    residuals(fit, type = type, new_stage = h, new_discharge = q, ...)
  }
  # the departure is the same; what it is measured against is wider
  for (type in c("difference", "percent")) {
    expect_equal(resid(type, new_measurement_sd = u), resid(type))
  }
  expect_true(all(
    abs(resid("scaled", new_measurement_sd = u)) < abs(resid("scaled"))
  ))
  # a gauging on the upper 95% limit for a gauging is at the 97.5th
  # percentile
  limit <- predict(fit, h, predlev = 0.95, new_measurement_sd = u)$pi_upr
  expect_equal(
    residuals(
      fit,
      type = "percentile",
      new_stage = h,
      new_discharge = limit,
      new_measurement_sd = u
    ),
    c(0.975, 0.975)
  )
})
