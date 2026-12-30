set.seed(1)

# Added variance schemes and var_linear(), in the least-squares fits.

sauze <- function() {
  testthat::skip_if_not_installed("RBaM")
  RBaM::SauzeGaugings
}

test_that("schemes add only as var_spec() plus estimated scatter", {
  v <- var_spec(var = 1:3) + var_prop()
  expect_s3_class(v, "rc_variance")
  expect_equal(v$type, "sum")
  expect_equal(v$values, 1:3)
  expect_equal(scatter_shape(v), "prop")
  # in either order
  expect_equal(var_linear() + var_spec(var = 1:3), var_spec(var = 1:3) + var_linear())
  expect_error(var_const() + var_prop(), "var_spec")
  expect_error(var_spec(var = 1:3) + var_spec(var = 1:3), "var_spec")
  expect_error(var_spec(var = 1:3) + var_power(), "var_spec")
  expect_error(var_spec(var = 1:3) + 1, "added to another")
  expect_output(print(v), "specified, for 3 gaugings, plus scatter")
})

test_that("with nothing known, added scatter is the classical fit", {
  tiny <- rep(1e-12, nrow(thompson))
  for (scheme in c("const", "prop")) {
    classic <- rc_powerlaw(discharge, stage, data = thompson, variance = scheme)
    added <- rc_powerlaw(
      discharge,
      stage,
      data = thompson,
      variance = var_spec(var = tiny) + resolve_variance(scheme, TRUE, "x")
    )
    expect_equal(coef(added), coef(classic), tolerance = 1e-5)
    # the estimated scatter is the residual standard error
    expect_equal(max(added$variance$scatter_sd), classic$rse, tolerance = 1e-4)
    at <- c(1, 3, 6)
    expect_equal(
      predict(added, new_stage = at, conflev = 0.9, predlev = 0.9, pred_sd = TRUE),
      predict(classic, new_stage = at, conflev = 0.9, predlev = 0.9, pred_sd = TRUE),
      tolerance = 1e-4
    )
  }
})

test_that("every fitting function fits added variances, with limits", {
  d <- sauze()
  fitters <- list(rc_powerlaw, rc_poly, rc_loess, rc_powerlaw2)
  for (fitter in fitters) {
    fit <- fitter(Q, H, data = d, variance = var_spec(sd = d$uQ) + var_prop())
    expect_true(fit$irls$converged)
    expect_equal(fit$variance$scatter_sd[["g1"]], 0)
    expect_gt(fit$variance$scatter_sd[["g2"]], 0)
    # the scheme as given is kept, to refit with
    expect_equal(fit$settings$variance$type, "sum")
    expect_null(fit$settings$variance$scatter_sd)
    p <- predict(fit, new_stage = c(1, NA, 3), conflev = 0.95, predlev = 0.95, pred_sd = TRUE)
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
  }
})

test_that("gaugings that scatter less than reported estimate no scatter", {
  d <- sauze()
  fit <- rc_powerlaw2(Q, H, data = d, breakpoint_start = 1, variance = var_spec(sd = 5 * d$uQ) + var_const())
  expect_lt(fit$variance$scatter_sd[["g1"]], 0.01 * mean(d$uQ))
  # and the reported variances are taken as they are, not rescaled
  expect_equal(fit$rse, 1)
  expect_equal(1 / fit$weights_used, (5 * d$uQ)^2, tolerance = 1e-3)
})

test_that("var_linear() estimates both parts, alone or added", {
  d <- sauze()
  alone <- rc_powerlaw2(Q, H, data = d, variance = "linear")
  expect_equal(alone$settings$variance$type, "linear")
  expect_true(all(alone$variance$scatter_sd >= 0))
  expect_output(print(alone$variance), "linear in the flow \\(estimated")
  added <- rc_powerlaw2(Q, H, data = d, variance = var_spec(sd = d$uQ) + var_linear())
  # knowing part of the variance leaves less to estimate
  expect_lt(
    scatter_at(added$variance$scatter_sd, 500),
    scatter_at(alone$variance$scatter_sd, 500)
  )
})

test_that("variances in a sum follow the gaugings that are kept", {
  d <- sauze()
  d$Q[3] <- NA
  fit <- suppressMessages(rc_powerlaw(
    Q,
    H,
    data = d,
    na_action = "drop",
    variance = var_spec(sd = d$uQ) + var_prop()
  ))
  expect_equal(nrow(fit$gaugings), nrow(d) - 1)
  expect_equal(fit$settings$variance$values, d$uQ[-3]^2)
  expect_error(
    suppressMessages(rc_powerlaw(
      Q,
      H,
      data = d,
      na_action = "drop",
      variance = var_spec(var = 1:2) + var_prop()
    )),
    "var_spec"
  )
})

test_that("the bootstrap refits added variances", {
  d <- sauze()
  fit <- rc_powerlaw(Q, H, data = d, variance = var_spec(sd = d$uQ) + var_prop())
  b <- predict(fit, new_stage = c(1, 3), conflev = 0.9, predlev = 0.9, method = method_boot(B = 20))
  expect_equal(attr(b, "B_success"), 20)
  expect_true(all(b$pi_lwr < b$ci_lwr & b$ci_upr < b$pi_upr))
})
