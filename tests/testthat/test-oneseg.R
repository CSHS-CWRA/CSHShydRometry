# The one-segment constructors: input handling, weighting schemes, and the
# limits each weighting leads to.

# The gaugings with a reported uncertainty, and variances from it: the
# uncertainty is a percentage of the discharge at two standard deviations.
spec_data <- function() {
  d <- thompson[!is.na(thompson$uncertainty_pct), ]
  d$variance <- (d$uncertainty_pct / 100 * d$discharge / 2)^2
  skip_if(nrow(d) < 10, "too few gaugings with a reported uncertainty")
  d
}

test_that("discharge and stage may be vectors or columns of data", {
  from_vectors <- rc_powerlaw(thompson$discharge, thompson$stage)
  from_columns <- rc_powerlaw(discharge, stage, data = thompson)
  expect_equal(from_vectors$curve_parameters, from_columns$curve_parameters)
})

test_that("arguments after discharge and stage must be named", {
  expect_error(rc_powerlaw(discharge, stage, thompson), class = "rlib_error_dots_nonempty")
  expect_error(
    rc_poly(discharge, stage, data = thompson, degre = 3),
    class = "rlib_error_dots_nonempty"
  )
})

test_that("column names are found when called from inside another function", {
  wrapper <- function(d) rc_powerlaw_log(discharge, stage, data = d)
  expect_equal(wrapper(thompson)$curve_parameters, rc_powerlaw_log(discharge, stage, data = thompson)$curve_parameters)
  local_q <- thompson$discharge
  local_h <- thompson$stage
  inner <- function() rc_powerlaw_log(local_q, local_h)
  expect_s3_class(inner(), "rc_powerlaw_log")
})

test_that("the commonest mistakes are named, not left to nls()", {
  # a formula, as lm() takes, leaves `stage` out
  expect_error(
    rc_powerlaw(discharge ~ stage, data = thompson),
    "`stage` is absent"
  )
  expect_error(rc_loess(data = thompson), "`discharge` is absent")
  # no more gaugings than parameters
  expect_error(
    rc_powerlaw(discharge, stage, data = thompson[1:3, ]),
    "3 parameters to estimate"
  )
  expect_no_error(
    rc_powerlaw(discharge, stage, data = thompson[1:3, ], offset = -1.3)
  )
  # a negative discharge
  expect_error(
    rc_powerlaw(c(-1, thompson$discharge), c(0, thompson$stage)),
    "1 gauging has a negative discharge"
  )
  expect_error(
    rc_powerlaw2(c(-1, thompson$discharge), c(0, thompson$stage)),
    "1 gauging has a negative discharge"
  )
  # a polynomial takes a gauging of no flow as it comes
  dry <- rbind(
    thompson[c("discharge", "stage")],
    tibble::tibble(discharge = 0, stage = -1.5)
  )
  expect_no_error(rc_poly(discharge, stage, data = dry, variance = "const"))
})

# The Thompson gaugings, and gaugings of no flow at the stages given.
with_dry <- function(...) {
  rbind(
    thompson[c("discharge", "stage")],
    tibble::tibble(discharge = 0, stage = c(...))
  )
}

test_that("where scatter vanishes with the flow, no flow bounds the offset", {
  free <- rc_powerlaw(discharge, stage, data = thompson)
  expect_lt(coef(free)[["c"]], -1)
  # below the offset the gaugings with flow give, it changes nothing
  low <- rc_powerlaw(discharge, stage, data = with_dry(-2))
  expect_equal(coef(low), coef(free))
  expect_equal(nobs(low), nobs(free) + 1)
  # above it, the offset is held at its stage; a lower one adds nothing
  held <- rc_powerlaw(discharge, stage, data = thompson, offset = -0.5)
  for (stages in list(-0.5, c(-0.5, -2))) {
    fit <- rc_powerlaw(discharge, stage, data = with_dry(stages))
    expect_equal(coef(fit), coef(held))
    expect_true(is.na(vcov(fit)["c", "c"]))
    # as given, so that a refit meets the gaugings of no flow again
    expect_null(fit$settings$offset)
  }
  fit <- rc_powerlaw(discharge, stage, data = with_dry(-0.5))
  expect_equal(tail(residuals(fit), 1), 0)
  expect_equal(tail(residuals(fit, type = "scaled"), 1), NaN)
  expect_equal(predict(fit, new_stage = -0.5)$fit, 0)
  expect_output(print(fit), "1 more, where the curve gives no flow")
  set.seed(1)
  expect_no_error(
    predict(fit, new_stage = 1, conflev = 0.9, method = method_boot(B = 10))
  )
  # under var_power() and on the log scale too
  power <- rc_powerlaw(
    discharge,
    stage,
    data = with_dry(-0.5),
    variance = "power"
  )
  expect_equal(coef(power)[["c"]], -0.5)
  logged <- rc_powerlaw_log(discharge, stage, data = with_dry(-0.5))
  expect_equal(logged$curve_parameters$c, -0.5)
  # flow at or below a stage with none: one curve cannot hold both
  expect_error(
    rc_powerlaw(discharge, stage, data = with_dry(0.5)),
    "one curve cannot hold both"
  )
  expect_error(
    rc_powerlaw_log(discharge, stage, data = with_dry(0.5)),
    "one curve cannot hold both"
  )
  expect_error(
    rc_powerlaw(discharge, stage, data = with_dry(-0.5), offset = -1),
    "below a gauging with no flow"
  )
})

test_that("where scatter is left at no flow, no flow is a gauging like any", {
  free <- rc_powerlaw(discharge, stage, data = thompson, variance = "const")
  # it draws the offset up, without holding it at its stage
  fit <- rc_powerlaw(
    discharge,
    stage,
    data = with_dry(-0.5),
    variance = "const"
  )
  expect_gt(coef(fit)[["c"]], coef(free)[["c"]])
  expect_lt(coef(fit)[["c"]], -0.5)
  expect_false(is.na(vcov(fit)["c", "c"]))
  # and gaugings with flow below it are no error
  d <- with_dry(0.5)
  schemes <- list(
    var_const(),
    var_linear(),
    var_spec(sd = pmax(0.05 * d$discharge, 1)),
    var_spec(sd = pmax(0.05 * d$discharge, 1)) + var_prop()
  )
  for (variance in schemes) {
    fit <- rc_powerlaw(discharge, stage, data = d, variance = variance)
    expect_equal(nobs(fit), nrow(d))
    expect_true(all(is.finite(coef(fit))))
  }
})

test_that("rc_powerlaw2() takes gaugings of no flow as rc_powerlaw() does", {
  fit_at <- function(data, ...) {
    rc_powerlaw2(discharge, stage, data = data, breakpoint_start = 2, ...)
  }
  free <- fit_at(thompson)
  c1 <- coef(free)[["c1"]]
  # below the lower offset the gaugings with flow give, it changes nothing
  low <- fit_at(with_dry(c1 - 1))
  expect_equal(coef(low), coef(free))
  expect_equal(nobs(low), nobs(free) + 1)
  # above it, the lower offset is held at its stage
  bound <- (c1 + min(thompson$stage)) / 2
  fit <- fit_at(with_dry(bound))
  expect_equal(coef(fit), coef(fit_at(thompson, offset = bound)))
  expect_equal(coef(fit)[["c1"]], bound)
  expect_true(is.na(vcov(fit)["c1", "c1"]))
  expect_null(fit$settings$offset)
  expect_equal(predict(fit, new_stage = bound)$fit, 0)
  expect_output(print(fit), "1 more, where the curve gives no flow")
  expect_error(fit_at(with_dry(0.5)), "one curve cannot hold both")
  # with scatter at no flow, it is a gauging like any other
  const <- fit_at(with_dry(0.5), variance = "const")
  expect_equal(nobs(const), nobs(free) + 1)
  expect_false(is.na(vcov(const)["c1", "c1"]))
})

test_that("rc_powerlaw2() holds a given offset of the lower segment", {
  fit <- rc_powerlaw2(
    discharge,
    stage,
    data = thompson,
    breakpoint_start = 2,
    offset = 0
  )
  expect_equal(coef(fit)[["c1"]], 0)
  expect_true(is.na(vcov(fit)["c1", "c1"]))
  expect_equal(fit$settings$offset, 0)
  expect_true(all(is.finite(predict(fit, c(1, 3), conflev = 0.9)$ci_lwr)))
  expect_error(
    rc_powerlaw2(discharge, stage, data = thompson, offset = 1),
    "below every gauged stage with flow"
  )
})

test_that("a missing value is an error, or dropped on request", {
  d <- thompson
  d$discharge[c(3, 10)] <- NA
  d$stage[20] <- NA
  fitters <- list(rc_powerlaw, rc_powerlaw_log, rc_poly, rc_loess, rc_powerlaw2)
  for (fitter in fitters) {
    expect_error(
      fitter(discharge, stage, data = d),
      "3 of 93 gaugings have a missing value \\(discharge: 2, stage: 1\\)"
    )
  }
  expect_message(
    fit <- rc_powerlaw(discharge, stage, data = d, na_action = "drop"),
    "Fitted without 3 of 93 gaugings"
  )
  expect_equal(nobs(fit), nrow(thompson) - 3L)
  expect_false(anyNA(fit$gaugings))
  expect_error(
    rc_powerlaw(discharge, stage, data = d, na_action = "omit"),
    "na_action"
  )
})

test_that("a gauging whose variance is missing cannot be used", {
  # most of the Thompson's gaugings have no uncertainty reported
  v <- (thompson$uncertainty_pct / 100 * thompson$discharge / 2)^2
  expect_error(
    rc_powerlaw(discharge, stage, data = thompson, variance = var_spec(var = v)),
    "74 of 93 gaugings have a missing value .*var_spec.*: 74"
  )
  expect_message(
    fit <- rc_powerlaw(
      discharge,
      stage,
      data = thompson,
      date = date,
      na_action = "drop",
      variance = var_spec(var = v) + var_prop()
    ),
    "Fitted without 74 of 93"
  )
  # the fit reports the gaugings it used, with their dates
  expect_equal(nobs(fit), 19L)
  expect_identical(fit$gaugings$date, thompson$date[!is.na(v)])
  expect_length(fit$weights_used, 19L)
})

test_that("var_spec() takes a vector, not a column of the fit's data", {
  d <- spec_data()
  d$uncertainty_sd <- d$uncertainty_pct / 100 * d$discharge / 2
  # evaluated where it is called, so a bare column name is not found
  expect_error(var_spec(sd = uncertainty_sd), "uncertainty_sd")
  expect_error(var_spec(var = "not numbers"))
  # one of sd and var, by name
  expect_error(var_spec(1:3), "must be empty")
  expect_error(var_spec(sd = 1:3, var = 1:3), "Exactly one of")
  expect_error(var_spec(), "One of")
  expect_equal(var_spec(sd = 1:3), var_spec(var = (1:3)^2))
  fits <- list(
    rc_powerlaw(discharge, stage, data = d, variance = var_spec(sd = d$uncertainty_sd)),
    rc_poly(discharge, stage, data = d, variance = var_spec(sd = d$uncertainty_sd)),
    rc_loess(discharge, stage, data = d, variance = var_spec(sd = d$uncertainty_sd),
             span = 1)
  )
  for (fit in fits) {
    expect_equal(fit$settings$variance$values, d$uncertainty_sd^2)
  }
})

test_that("specified variances stay aligned when gaugings are dropped", {
  d <- spec_data()
  w <- d$variance
  d$discharge[2] <- NA
  fit <- suppressMessages(rc_powerlaw(
    discharge,
    stage,
    data = d,
    na_action = "drop",
    variance = var_spec(var = w)
  ))
  expect_equal(fit$weights_used, 1 / w[-2])
})

test_that("weights of the wrong length are an error", {
  expect_error(rc_powerlaw(discharge, stage, data = thompson, variance = var_spec(var = 1:3)))
  expect_error(rc_poly(discharge, stage, data = thompson, variance = var_spec(var = 1:3)))
  expect_error(rc_loess(discharge, stage, data = thompson, variance = var_spec(var = 1:3)))
})

test_that("invalid levels are rejected", {
  fit <- rc_powerlaw(discharge, stage, data = thompson)
  expect_error(predict(fit, new_stage = 3, conflev = 1.5))
  expect_error(predict(fit, new_stage = 3, predlev = -0.1))
})

test_that("an unknown weighting scheme is an error", {
  expect_error(rc_powerlaw(discharge, stage, data = thompson, variance = "bogus"))
})

test_that("predict() defaults to the observed stage range", {
  fit <- rc_powerlaw_log(discharge, stage, data = thompson)
  p <- predict(fit)
  expect_equal(nrow(p), 1000L)
  expect_equal(range(p$stage), range(thompson$stage))
})

test_that("print() describes the fit and returns it invisibly", {
  fit <- rc_powerlaw(discharge, stage, data = thompson)
  expect_output(out <- withVisible(print(fit)), "Call:\\nrc_powerlaw")
  expect_false(out$visible)
  expect_identical(out$value, fit)
})

# -- rc_powerlaw --------------------------------------------------------------------

test_that("rc_powerlaw: proportional weights give sensible limits", {
  fit <- rc_powerlaw(discharge, stage, data = thompson, variance = "prop")
  expect_equal(fit$settings$variance$type, "prop")
  p <- predict(fit, new_stage = c(1, 3, 6), conflev = 0.95, predlev = 0.95)
  expect_true(all(p$ci_lwr < p$fit & p$fit < p$ci_upr))
  expect_true(all(p$pi_lwr < p$ci_lwr & p$ci_upr < p$pi_upr))
  # constant coefficient of variation: the prediction band widens with flow
  expect_true(all(diff(p$pi_upr - p$pi_lwr) > 0))
})

test_that("rc_powerlaw: specified weights give NA prediction limits with a note", {
  d <- spec_data()
  fit <- rc_powerlaw(discharge, stage, data = d, variance = var_spec(var = d$variance))
  expect_message(
    p <- predict(fit, new_stage = c(1, 3), conflev = 0.95, predlev = 0.95),
    "specified weights"
  )
  expect_true(all(is.finite(p$ci_lwr)))
  expect_true(all(is.na(p$pi_upr)))
})

# -- rc_poly -------------------------------------------------------------------

test_that("rc_poly: degree sets the number of coefficients", {
  for (deg in 1:3) {
    fit <- rc_poly(discharge, stage, data = thompson, degree = deg)
    expect_named(fit$curve_parameters, paste0("b", 0:deg))
  }
  expect_error(rc_poly(discharge, stage, data = thompson, degree = 0))
})

test_that("rc_poly: a straight line matches lm()", {
  fit <- rc_poly(
    discharge,
    stage,
    data = thompson,
    degree = 1,
    variance = "const"
  )
  ref <- stats::lm(discharge ~ stage, data = thompson)
  expect_equal(unname(coef(fit)), unname(stats::coef(ref)))
})

test_that("rc_poly: proportional weights fit and give limits", {
  fit <- rc_poly(discharge, stage, data = thompson, variance = "prop")
  expect_s3_class(fit$model, "nls")
  p <- predict(fit, new_stage = c(1, 3, 6), conflev = 0.95, predlev = 0.95)
  expect_named(p, c("stage", "fit", "ci_lwr", "ci_upr", "pi_lwr", "pi_upr", "extrapolated"))
  expect_true(all(p$ci_lwr < p$fit & p$fit < p$ci_upr))
  expect_true(all(p$pi_lwr < p$ci_lwr & p$ci_upr < p$pi_upr))
})

test_that("rc_poly: specified weights give NA prediction limits with a note", {
  d <- spec_data()
  fit <- rc_poly(discharge, stage, data = d, variance = var_spec(var = d$variance))
  expect_equal(fit$settings$variance$type, "spec")
  expect_message(
    p <- predict(fit, new_stage = c(1, 3), conflev = 0.95, predlev = 0.95),
    "specified weights"
  )
  expect_true(all(is.finite(p$ci_lwr)))
  expect_true(all(is.na(p$pi_lwr)))
})

# -- rc_loess ------------------------------------------------------------------

test_that("rc_loess: every weighting fits", {
  d <- spec_data()
  fits <- list(
    none = rc_loess(discharge, stage, data = thompson),
    prop = rc_loess(discharge, stage, data = thompson, variance = "prop"),
    spec = rc_loess(discharge, stage, data = d, variance = var_spec(var = d$variance),
                    span = 1)
  )
  for (nm in names(fits)) {
    p <- predict(fits[[nm]], new_stage = 3, conflev = 0.95)
    expect_true(is.finite(p$fit), info = nm)
    expect_true(p$ci_lwr < p$ci_upr, info = nm)
  }
})

test_that("rc_loess: without extrapolation, stages outside the data give NA", {
  fit <- rc_loess(discharge, stage, data = thompson, extrapolate = FALSE)
  p <- predict(fit, new_stage = c(max(thompson$stage) + 1, 3))
  expect_true(is.na(p$fit[1]))
  expect_true(is.finite(p$fit[2]))
})

test_that("rc_loess: prediction limits are NA with a note", {
  fit <- rc_loess(discharge, stage, data = thompson)
  expect_message(
    p <- predict(fit, new_stage = 3, predlev = 0.95),
    "not implemented"
  )
  expect_true(is.na(p$pi_lwr))
})

# -- log scale -----------------------------------------------------------------

test_that("log-scale fits report bias-corrected coefficients", {
  for (fit in list(rc_powerlaw_log(discharge, stage, data = thompson),
                   rc_powerlaw_log(discharge, stage, data = thompson, offset = -1.3))) {
    expect_gt(fit$a_corrected[["nbc"]], fit$curve_parameters$a)
    expect_true(fit$curve_parameters$c < min(thompson$stage))
  }
})

test_that("log-scale limits are positive", {
  for (fit in list(rc_powerlaw_log(discharge, stage, data = thompson),
                   rc_powerlaw_log(discharge, stage, data = thompson, offset = -1.3))) {
    p <- predict(fit, new_stage = c(1, 3), conflev = 0.95, predlev = 0.95)
    expect_true(all(p$pi_lwr > 0))
  }
})

test_that("a known c is held fixed, and gives a linear fit on the log scale", {
  fit <- rc_powerlaw_log(discharge, stage, data = thompson, offset = -1.3)
  expect_equal(fit$curve_parameters$c, -1.3)
  expect_equal(fit$settings$offset, -1.3)
  expect_s3_class(fit$model, "lm")
  expect_null(rc_powerlaw_log(discharge, stage, data = thompson)$settings$offset)
  expect_error(
    rc_powerlaw_log(discharge, stage, data = thompson, offset = min(thompson$stage)),
    "`offset` must be below"
  )
})

test_that("fixing c at its estimate keeps the curve but narrows the limits", {
  # this is what the former rc_log_ols() did: estimate c, then treat it as
  # known, leaving its uncertainty out of the limits
  est <- rc_powerlaw_log(discharge, stage, data = thompson)
  fixed <- rc_powerlaw_log(discharge, stage, data = thompson, offset = est$curve_parameters$c)
  expect_equal(fixed$curve_parameters$a, est$curve_parameters$a, tolerance = 1e-6)
  expect_equal(fixed$curve_parameters$b, est$curve_parameters$b, tolerance = 1e-6)
  p_est <- predict(est, new_stage = 3, conflev = 0.95)
  p_fixed <- predict(fixed, new_stage = 3, conflev = 0.95)
  expect_equal(p_fixed$fit, p_est$fit, tolerance = 1e-6)
  expect_lt(p_fixed$ci_upr - p_fixed$ci_lwr, p_est$ci_upr - p_est$ci_lwr)
})

test_that("the log-scale fit explains why it takes no variance scheme", {
  expect_error(
    rc_powerlaw_log(discharge, stage, data = thompson, variance = "prop"),
    "not implemented for the log-scale fit"
  )
  # other stray arguments still get the usual error
  expect_error(
    rc_powerlaw_log(discharge, stage, data = thompson, zero_flow = 1),
    class = "rlib_error_dots_nonempty"
  )
})


test_that("rc_powerlaw() holds a given offset fixed, under every weighting", {
  for (scheme in list("const", "prop", "power")) {
    est <- rc_powerlaw(discharge, stage, data = thompson, variance = scheme)
    fixed <- rc_powerlaw(discharge, stage, data = thompson, variance = scheme,
                         offset = est$curve_parameters$c)
    expect_equal(fixed$curve_parameters$c, est$curve_parameters$c)
    expect_equal(fixed$settings$offset, est$curve_parameters$c)
    expect_named(coef(fixed$model), c("a", "b"))
    # the same curve, with limits that leave out the uncertainty in c
    expect_equal(coef(fixed), coef(est), tolerance = 1e-4)
    p_est <- predict(est, new_stage = 3, conflev = 0.95, predlev = 0.95)
    p_fixed <- predict(fixed, new_stage = 3, conflev = 0.95, predlev = 0.95)
    expect_equal(p_fixed$fit, p_est$fit, tolerance = 1e-4)
    expect_lt(p_fixed$ci_upr - p_fixed$ci_lwr, p_est$ci_upr - p_est$ci_lwr)
  }
  expect_error(
    rc_powerlaw(discharge, stage, data = thompson, offset = min(thompson$stage)),
    "`offset` must be below"
  )
})
