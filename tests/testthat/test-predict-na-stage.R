set.seed(1)

# predict() returns a row for each stage given, NA where the stage is NA.

# the gaugings with a reported uncertainty, for fits given `measurement_sd`
known <- thompson[!is.na(thompson$uncertainty_pct), ]
known$sd <- known$uncertainty_pct / 100 * known$discharge / 2
fit <- function(fun, ..., data = thompson) {
  fun(discharge, stage, data = data, ...)
}
fits <- list(
  powerlaw_none = fit(rc_powerlaw),
  powerlaw_prop = fit(rc_powerlaw, variance = "prop"),
  powerlaw_power = fit(rc_powerlaw, variance = var_power()),
  powerlaw_known = fit(rc_powerlaw, measurement_sd = sd, data = known),
  powerlaw_offset = fit(rc_powerlaw, offset = -1.3),
  powerlaw_offset_prop = fit(rc_powerlaw, offset = -1.3, variance = "prop"),
  powerlaw_offset_power = fit(
    rc_powerlaw,
    offset = -1.3,
    variance = var_power()
  ),
  log = fit(rc_powerlaw_log),
  log_offset = fit(rc_powerlaw_log, offset = -1.3),
  poly_none = fit(rc_poly),
  poly_prop = fit(rc_poly, variance = "prop"),
  poly_known = fit(rc_poly, measurement_sd = sd, data = known),
  loess_none = fit(rc_loess),
  loess_prop = fit(rc_loess, variance = "prop"),
  twoseg_prop = fit(rc_powerlaw2, breakpoint_start = 2, variance = "prop")
)
# Thompson's two-segment fit converges only with proportional weights; the
# Ardeche at Sauze, in RBaM, fits under the other schemes
if (requireNamespace("RBaM", quietly = TRUE)) {
  sauze <- RBaM::SauzeGaugings
  fits$twoseg_none <- rc_powerlaw2(Q, H, data = sauze, breakpoint_start = 1)
  fits$twoseg_known <- rc_powerlaw2(
    Q,
    H,
    data = sauze,
    measurement_sd = uQ,
    breakpoint_start = 1
  )
}
# two stages among the fit's gaugings, either side of any breakpoint
stages_of <- function(object) {
  unname(stats::quantile(object$gaugings$stage, c(0.1, 0.9)))
}
limits <- function(object, stage, ...) {
  suppressMessages(
    predict(object, new_stage = stage, conflev = 0.95, predlev = 0.9, ...)
  )
}

test_that("NA stages give NA rows, and leave the others as they were", {
  for (name in names(fits)) {
    object <- fits[[name]]
    present <- stages_of(object)
    stage <- c(present[1], NA, present[2], NA)
    out <- limits(object, stage)
    complete <- limits(object, present)
    expect_identical(out$stage, stage, label = name)
    expect_named(out, names(complete), label = name)
    expect_true(all(is.na(out[c(2, 4), -1])), label = name)
    expect_identical(
      as.data.frame(out[c(1, 3), ]),
      as.data.frame(complete),
      label = name
    )
  }
})

test_that("stages that are all NA give all NA, in the usual columns", {
  for (name in names(fits)) {
    out <- limits(fits[[name]], c(NA_real_, NA_real_))
    expect_named(
      out,
      c("stage", "fit", "ci_lwr", "ci_upr", "pi_lwr", "pi_upr", "extrapolated"),
      label = name
    )
    expect_equal(nrow(out), 2, label = name)
    expect_true(all(is.na(out)), label = name)
    expect_named(
      predict(fits[[name]], new_stage = NA_real_),
      c("stage", "fit", "extrapolated"),
      label = name
    )
  }
})

test_that("the bootstrap takes NA stages too", {
  boot <- function(stage) {
    set.seed(1)
    limits(fits$twoseg_prop, stage, method = method_boot(B = 8))
  }
  out <- boot(c(1.5, NA, 6))
  expect_equal(out[c(1, 3), ], boot(c(1.5, 6)), ignore_attr = TRUE)
  expect_true(all(is.na(out[2, -1])))
  expect_equal(attr(out, "B_success"), 8)
})

test_that("an infinite stage is still an error", {
  for (name in names(fits)) {
    expect_error(predict(fits[[name]], new_stage = c(2, Inf)), label = name)
    expect_error(predict(fits[[name]], new_stage = c(NA, Inf)), label = name)
  }
})

test_that("what is built on predict() takes NA stages", {
  object <- fits$powerlaw_prop
  expect_equal(
    is.na(residuals(
      object,
      type = "percentile",
      new_stage = c(2, NA),
      new_discharge = c(500, 500)
    )),
    c(FALSE, TRUE)
  )
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  expect_no_error(plot(object, new_stage = c(2, NA), new_discharge = c(500, 1)))
})
