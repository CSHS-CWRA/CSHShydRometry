set.seed(1)

# predict(include_pred_sd = TRUE): the prediction standard deviation.

fit <- rc_powerlaw(discharge, stage, data = thompson, variance = "prop")
at <- c(2, 6, 9.5)

test_that("pred_sd is the standard deviation behind the prediction limits", {
  fits <- list(
    fit,
    rc_powerlaw(discharge, stage, data = thompson),
    rc_powerlaw(discharge, stage, data = thompson, variance = var_power()),
    rc_powerlaw(discharge, stage, data = thompson, offset = -1.3),
    rc_poly(discharge, stage, data = thompson),
    rc_poly(discharge, stage, data = thompson, variance = "prop"),
    rc_powerlaw2(
      discharge,
      stage,
      data = thompson,
      variance = "prop",
      breakpoint_start = 2
    )
  )
  for (f in fits) {
    out <- predict(f, new_stage = at, predlev = 0.9, include_pred_sd = TRUE)
    expect_named(out, c("stage", "fit", "pi_lwr", "pi_upr", "pred_sd", "extrapolated"))
    quantile <- qt(0.95, df = residual_df(f))
    expect_equal(out$pred_sd, (out$pi_upr - out$fit) / quantile)
    # the same without the limits, and absent unless asked for
    alone <- predict(f, new_stage = at, include_pred_sd = TRUE)
    expect_named(alone, c("stage", "fit", "pred_sd", "extrapolated"))
    expect_equal(alone$pred_sd, out$pred_sd)
    expect_named(predict(f, new_stage = at), c("stage", "fit", "extrapolated"))
  }
})

test_that("pred_sd is more than the scatter, and more so beyond the gaugings", {
  out <- predict(fit, new_stage = at, include_pred_sd = TRUE)
  scatter <- fit$rse * out$fit
  expect_true(all(out$pred_sd > scatter))
  excess <- out$pred_sd / scatter
  expect_gt(excess[3], excess[1])
})

test_that("a fit on the log scale gives the lognormal's pred_sd", {
  for (offset in list(NULL, -1.3)) {
    f <- rc_powerlaw_log(discharge, stage, data = thompson, offset = offset)
    out <- predict(f, new_stage = at, predlev = 0.9, include_pred_sd = TRUE)
    # the standard deviation of the log, from the limits
    log_sd <- (log(out$pi_upr) - log(out$fit)) / qt(0.95, df = residual_df(f))
    expect_true(all(log_sd > f$rse))
    # of a lognormal with median `fit`, checked by simulation at one stage
    expect_equal(
      out$pred_sd,
      out$fit * sqrt(exp(log_sd^2) * (exp(log_sd^2) - 1))
    )
    set.seed(1)
    draws <- rlnorm(1e6, meanlog = log(out$fit[1]), sdlog = log_sd[1])
    expect_equal(out$pred_sd[1], sd(draws), tolerance = 0.01)
  }
  # close to the fit on the original scale with proportional variance
  log_fit <- rc_powerlaw_log(discharge, stage, data = thompson)
  expect_equal(
    predict(log_fit, new_stage = at, include_pred_sd = TRUE)$pred_sd,
    predict(fit, new_stage = at, include_pred_sd = TRUE)$pred_sd,
    tolerance = 0.05
  )
})

test_that("a loess fit has a pred_sd, behind its prediction limits", {
  fits <- list(
    rc_loess(discharge, stage, data = thompson),
    rc_loess(discharge, stage, data = thompson, variance = "const")
  )
  for (f in fits) {
    expect_no_message(
      out <- predict(f, new_stage = c(2, 6), include_pred_sd = TRUE)
    )
    expect_named(out, c("stage", "fit", "pred_sd", "extrapolated"))
    limits <- predict(f, new_stage = c(2, 6), predlev = 0.9)
    expect_equal(
      out$pred_sd,
      (limits$pi_upr - limits$fit) / qt(0.95, residual_df(f))
    )
  }
})

test_that("pred_sd comes back NA for an NA stage", {
  out <- predict(fit, new_stage = c(2, NA, 6), include_pred_sd = TRUE)
  expect_equal(is.na(out$pred_sd), c(FALSE, TRUE, FALSE))
  expect_equal(
    out$pred_sd[c(1, 3)],
    predict(fit, new_stage = c(2, 6), include_pred_sd = TRUE)$pred_sd
  )
  all_na <- predict(fit, new_stage = NA_real_, include_pred_sd = TRUE)
  expect_named(all_na, c("stage", "fit", "pred_sd", "extrapolated"))
})

test_that("the bootstrap gives its own pred_sd", {
  two <- rc_powerlaw2(
    discharge,
    stage,
    data = thompson,
    variance = "prop",
    breakpoint_start = 2
  )
  boot <- function(...) {
    set.seed(1)
    predict(two, new_stage = c(1.5, 6), method = method_boot(B = 8), ...)
  }
  out <- boot(predlev = 0.9, include_pred_sd = TRUE)
  expect_named(out, c("stage", "fit", "pi_lwr", "pi_upr", "pred_sd", "extrapolated"))
  quantile <- qt(0.95, df = residual_df(two))
  expect_equal(out$pred_sd, (out$pi_upr - out$fit) / quantile)
  # asking for it does not change the limits
  expect_equal(boot(predlev = 0.9)$pi_upr, out$pi_upr)
  expect_equal(boot(include_pred_sd = TRUE)$pred_sd, out$pred_sd)
})

test_that("pred_sd is TRUE or FALSE, and reaches rating_table()", {
  expect_error(predict(fit, include_pred_sd = "yes"))
  expect_error(predict(fit, include_pred_sd = NA))
  table <- rating_table(fit, n = 5, include_pred_sd = TRUE)
  expect_named(table, c("stage", "discharge", "pred_sd", "extrapolated"))
})
