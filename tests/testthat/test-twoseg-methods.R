set.seed(1)

# The two-segment interval methods, and the dispatcher over them.

two_seg_fit <- function(combine = "replace", breakpoint_start = 2) {
  rc_powerlaw2(
    thompson$discharge,
    thompson$stage,
    combine = combine,
    variance = "prop",
    breakpoint_start = breakpoint_start
  )
}

test_that("predict() defaults to the delta method", {
  fit <- two_seg_fit()
  hp <- c(1, 3, 6)
  expect_equal(
    predict(fit, hp, conflev = 0.95)[1:4],
    delta_limits_2seg(fit, new_stage = hp, conflev = 0.95)
  )
})

test_that("the k-averaged and simulation methods are not part of this package", {
  fit <- two_seg_fit()
  expect_error(
    predict(fit, new_stage = 3, conflev = 0.95, method = "kavg")
  )
  expect_error(predict(fit, new_stage = 3, conflev = 0.95, method = "sim"))
  expect_false(exists("sim_limits_2seg", where = asNamespace("CSHShydRometry")))
  expect_false(exists("kavg_limits_2seg", where = asNamespace("CSHShydRometry")))
})

test_that("every interval method returns the same columns", {
  fit <- two_seg_fit()
  hp <- c(1, 3)
  # the limits functions; predict() adds `extrapolated` to them
  want <- c("stage", "fit", "ci_lwr", "ci_upr")
  expect_named(delta_limits_2seg(fit, new_stage = hp, conflev = 0.95), want)
  expect_named(
    suppressWarnings(
      boot_limits(fit, new_stage = hp, conflev = 0.95, predlev = NULL,
                       settings = method_boot(B = 25))
    ),
    want
  )
})

test_that("the fitted curve is the same whichever method is asked for", {
  fit <- two_seg_fit()
  hp <- c(1, 3, 6)
  d <- delta_limits_2seg(fit, new_stage = hp, conflev = NULL)
  b <- suppressWarnings(
    boot_limits(fit, new_stage = hp, conflev = NULL, predlev = NULL,
                     settings = method_boot(B = 25))
  )
  expect_equal(d$fit, b$fit)
})

test_that("both ways of combining the segments fit and predict", {
  # the compound fit needs the default search over starting breakpoints
  for (cfg in c("replace", "add")) {
    fit <- two_seg_fit(cfg, breakpoint_start = NULL)
    expect_s3_class(fit, "rc_powerlaw2")
    expect_s3_class(fit, "rating_curve")
    p <- predict(fit, new_stage = c(1, 3), conflev = 0.95)
    expect_true(all(is.finite(p$fit)))
  }
})

test_that("the bootstrap refits with the arguments the fit was made with", {
  fit <- two_seg_fit()
  expect_equal(fit$settings$combine, "replace")
  expect_equal(fit$settings$variance$type, "prop")
  expect_equal(fit$settings$breakpoint_start, 2)
})

test_that("stage defaults to the observed stage range everywhere", {
  fit <- two_seg_fit()
  p <- predict(fit, conflev = NULL)
  expect_equal(nrow(p), 1000L)
  expect_equal(range(p$stage), range(thompson$stage))
})

test_that("predict() and the limits functions agree at their defaults", {
  fit <- two_seg_fit()
  hp <- c(1, 3)
  # they all default to computing no intervals at all, so the bare call
  # returns the curve and nothing else
  expect_named(predict(fit, new_stage = hp), c("stage", "fit", "extrapolated"))
  expect_named(delta_limits_2seg(fit, new_stage = hp), c("stage", "fit"))
})
