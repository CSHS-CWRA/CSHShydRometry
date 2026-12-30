# The promise this package makes about predict(): the columns you get back
# depend only on which of conflev and predlev you asked for -- never on the
# model, the weighting, or the interval method. That is what lets results from
# different approaches be stacked with rbind().

one_seg_fits <- function() {
  discharge <- thompson$discharge
  stage <- thompson$stage
  list(
    rc_powerlaw_log_offset = rc_powerlaw_log(discharge, stage, offset = -1.3),
    rc_powerlaw_log = rc_powerlaw_log(discharge, stage),
    rc_powerlaw = rc_powerlaw(discharge, stage),
    rc_power_var_power = rc_powerlaw(discharge, stage, variance = var_power()),
    rc_poly = rc_poly(discharge, stage),
    rc_loess = rc_loess(discharge, stage)
  )
}

two_seg_fit <- function() {
  rc_powerlaw2(
    thompson$discharge,
    thompson$stage,
    variance = "prop",
    breakpoint_start = 2
  )
}

test_that("every one-segment model returns the same columns", {
  fits <- one_seg_fits()
  want <- c("stage", "fit", "ci_lwr", "ci_upr", "pi_lwr", "pi_upr", "extrapolated")
  for (nm in names(fits)) {
    p <- suppressMessages(
      predict(fits[[nm]], new_stage = c(1, 3), conflev = 0.95, predlev = 0.95)
    )
    expect_named(p, want, info = nm)
  }
})

test_that("results from different models stack with rbind()", {
  fits <- one_seg_fits()
  rows <- lapply(names(fits), function(nm) {
    p <- suppressMessages(
      predict(fits[[nm]], new_stage = c(1, 3), conflev = 0.95, predlev = 0.95)
    )
    cbind(model = nm, as.data.frame(p))
  })
  stacked <- do.call(rbind, rows)
  expect_equal(nrow(stacked), 2 * length(fits))
})

test_that("asking for neither level returns neither set of columns", {
  fit <- rc_powerlaw(thompson$discharge, thompson$stage)
  p <- predict(fit, new_stage = c(1, 3))
  expect_named(p, c("stage", "fit", "extrapolated"))
})

test_that("conflev alone returns only confidence columns", {
  fit <- rc_powerlaw(thompson$discharge, thompson$stage)
  p <- predict(fit, new_stage = c(1, 3), conflev = 0.95)
  expect_named(p, c("stage", "fit", "ci_lwr", "ci_upr", "extrapolated"))
})

test_that("a single prediction stage works", {
  # regression test: indexing a one-row matrix used to drop it to a vector,
  # so predicting at exactly one stage failed
  fits <- one_seg_fits()
  for (nm in names(fits)) {
    p <- suppressMessages(
      predict(fits[[nm]], new_stage = 3, conflev = 0.95, predlev = 0.95)
    )
    expect_equal(nrow(p), 1L, info = nm)
    expect_true(is.finite(p$fit), info = nm)
  }
  p2 <- predict(two_seg_fit(), new_stage = 3, conflev = 0.95)
  expect_equal(nrow(p2), 1L)
})

test_that("specified weights give NA prediction limits, not missing columns", {
  d <- thompson[!is.na(thompson$uncertainty_pct), ]
  skip_if(nrow(d) < 10, "too few gaugings with a reported uncertainty")
  sd <- d$uncertainty_pct / 100 * d$discharge / 2
  fit <- rc_powerlaw(d$discharge, d$stage, variance = var_spec(sd = sd))
  p <- suppressMessages(
    predict(fit, new_stage = c(1, 3), conflev = 0.95, predlev = 0.95)
  )
  expect_true(all(c("pi_lwr", "pi_upr") %in% names(p)))
  expect_true(all(is.na(p$pi_lwr)))
  expect_true(all(is.finite(p$ci_lwr)))
})

test_that("predict() rejects arguments it does not take", {
  one <- rc_powerlaw(discharge, stage, data = thompson)
  for (fit in list(
    one,
    rc_powerlaw_log(discharge, stage, data = thompson),
    rc_poly(discharge, stage, data = thompson),
    rc_loess(discharge, stage, data = thompson)
  )) {
    # a method there isn't, and bootstrap settings outside method_boot()
    expect_error(predict(fit, new_stage = 3, method = "mcmc"))
    expect_error(predict(fit, new_stage = 3, B = 50),
                 class = "rlib_error_dots_nonempty")
    expect_error(predict(fit, new_stage = 3, method = "boot", N = 50),
                 class = "rlib_error_dots_nonempty")
  }
  # the old name for new_stage, and a misspelt level
  expect_error(predict(one, stage = 3), class = "rlib_error_dots_nonempty")
  expect_error(predict(one, new_stage = 3, conflevel = 0.9),
               class = "rlib_error_dots_nonempty")
  # bootstrap settings outside method_boot()
  two <- two_seg_fit()
  expect_error(predict(two, new_stage = 3, B = 50),
               class = "rlib_error_dots_nonempty")
})

test_that("the stages can be given first, unnamed", {
  fit <- rc_powerlaw(discharge, stage, data = thompson)
  expect_equal(predict(fit, c(1, 3, 6)), predict(fit, new_stage = c(1, 3, 6)))
})

test_that("stages beyond the gaugings are marked as extrapolated", {
  gauged <- range(thompson$stage)
  at <- c(gauged[1] - 0.1, gauged, gauged[2] + 0.1, NA)
  for (fit in c(one_seg_fits(), list(two_seg_fit()))) {
    p <- suppressMessages(predict(fit, at, conflev = 0.9))
    expect_identical(p$extrapolated, c(TRUE, FALSE, FALSE, TRUE, NA))
    expect_false(any(predict(fit)$extrapolated))
  }
  # rating_table() carries the same column
  expect_identical(
    rating_table(one_seg_fits()$rc_powerlaw, n = 3)$extrapolated,
    c(FALSE, FALSE, TRUE)
  )
})

test_that("a power law has no flow at or below its offset", {
  ask <- function(fit, at, ...) {
    predict(fit, at, conflev = 0.9, predlev = 0.9, pred_sd = TRUE, ...)
  }
  zero <- c(fit = 0, ci_lwr = 0, ci_upr = 0)
  # scatter in proportion to the flow: none where there is no flow
  for (fit in c(one_seg_fits()[1:4], list(two_seg_fit()))) {
    offset <- offset_of(fit)
    expect_true(is.finite(offset))
    p <- ask(fit, c(offset - 1, offset, 3))
    expect_equal(unlist(p[1, 2:7]), c(zero, pi_lwr = 0, pi_upr = 0, pred_sd = 0))
    expect_equal(p[2, 2:7], p[1, 2:7])
    expect_gt(p$ci_lwr[3], 0)
  }
  # constant scatter: a gauging scatters as widely about no flow
  const <- rc_powerlaw(discharge, stage, data = thompson, variance = "const")
  p <- ask(const, c(coef(const)[["c"]] - 1, 3))
  expect_equal(unlist(p[1, 2:4]), zero)
  expect_equal(p$pred_sd[1], const$rse)
  expect_equal(p$pi_upr[1], -p$pi_lwr[1])
  expect_equal(p$pi_upr[1], stats::qt(0.95, nrow(thompson) - 3) * const$rse)
  # a curve with no offset is left alone
  expect_identical(offset_of(one_seg_fits()$rc_poly), -Inf)
  # the bootstrap: zero in the fit, and in every resample whose own offset
  # is above the stage, so the resamples are kept, not dropped
  fit <- one_seg_fits()$rc_powerlaw
  for (f in list(fit, one_seg_fits()$rc_powerlaw_log)) {
    set.seed(1)
    b <- ask(f, c(offset_of(f) - 1, offset_of(f) + 0.02, 3), method = method_boot(B = 40))
    expect_equal(attr(b, "B_success"), 40)
    expect_equal(unlist(b[1, 2:7]), c(zero, pi_lwr = 0, pi_upr = 0, pred_sd = 0))
    expect_equal(b$ci_lwr[2], 0)
    expect_gt(b$ci_upr[2], 0)
    expect_true(all(is.finite(unlist(b[2:7]))))
  }
})
