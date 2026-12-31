set.seed(1)

# Two-segment fitting arguments, and the interval methods under each
# weighting. Sauze (from RBaM) is used where the fit needs a clear change of
# control; the Thompson is enough for argument checking.

sauze <- function() {
  skip_if_not_installed("RBaM")
  RBaM::SauzeGaugings
}

# A piecewise power law with a break at stage 1.5, and deterministic scatter.
two_control <- function() {
  stage <- seq(0.2, 3, length.out = 40)
  k <- 1.5
  mu <- ifelse(
    stage < k,
    10 * stage^1.5,
    10 * k^1.5 / (k - 1)^2.5 * (stage - 1)^2.5
  )
  data.frame(stage = stage, discharge = mu * (1 + 0.03 * sin(7 * seq_along(stage))))
}

sauze_fit <- function(combine = "replace", variance = "const") {
  d <- sauze()
  # "known": the gaugings' reported uncertainties, and scatter beyond them
  known <- identical(variance, "known")
  rc_powerlaw2(
    Q,
    H,
    data = d,
    combine = combine,
    measurement_sd = if (known) uQ else 0,
    variance = if (known) "prop" else variance,
    breakpoint_start = 1
  )
}

# -- arguments -----------------------------------------------------------------

test_that("too few gaugings is an error", {
  expect_error(rc_powerlaw2(1:6, 1:6), "at least 7 gaugings: there are 6")
})

test_that("a misspelled argument is an error, not ignored", {
  expect_error(
    rc_powerlaw2(discharge, stage, data = thompson, kstrat = 2),
    "must be empty"
  )
  fit <- rc_powerlaw2(Q, H, data = sauze(), breakpoint_start = 1)
  expect_error(
    predict(fit, new_stage = 2, method = "boot", N = 10),
    "must be empty"
  )
  expect_error(method_boot(N = 10), "unused argument")
})

test_that("breakpoint holds the breakpoint at a stage", {
  fit <- rc_powerlaw2(Q, H, data = sauze(), breakpoint = 1.8)
  expect_equal(fit$curve_parameters[["k"]], 1.8)
  expect_equal(fit$settings$breakpoint, 1.8)
  expect_equal(fit$breakpoint_search$start, 1.8)
  # A breakpoint that is given is known, not estimated: it is no parameter
  # of the model, so it takes no degree of freedom and widens no limit.
  free <- rc_powerlaw2(Q, H, data = sauze())
  held <- rc_powerlaw2(
    Q,
    H,
    data = sauze(),
    breakpoint = free$curve_parameters$k
  )
  expect_false("k" %in% names(coef(held$model)))
  expect_equal(coef(held), coef(free), tolerance = 1e-4)
  expect_equal(df.residual(held$model), df.residual(free$model) + 1)
  se <- function(fit) sqrt(diag(vcov(fit)))[c("a1", "b1", "c1", "b2", "c2")]
  expect_true(all(se(held) < se(free)))
  width <- function(fit) {
    limits <- predict(fit, new_stage = c(0.5, 1, 2, 4), conflev = 0.95)
    limits$ci_upr - limits$ci_lwr
  }
  expect_true(all(width(held) < width(free)))
  # held, there is nothing to search for
  expect_error(
    rc_powerlaw2(Q, H, data = sauze(), breakpoint = 1.8, breakpoint_start = 1),
    "nothing to search for"
  )
  expect_error(
    rc_powerlaw2(
      Q,
      H,
      data = sauze(),
      breakpoint = 1.8,
      breakpoint_range = c(1, 2)
    ),
    "nothing to search for"
  )
  expect_error(rc_powerlaw2(Q, H, data = sauze(), breakpoint = c(1, 2)))
  # the old arguments are gone
  expect_error(
    rc_powerlaw2(Q, H, data = sauze(), kstart = 1.8, kfixed = TRUE),
    "must be empty"
  )
})

test_that("breakpoint_range limits the breakpoint search", {
  # Synthetic gaugings with a clear break at stage 1.5: the Sauze fits are too
  # sensitive to their starting values to test the bounds on reliably across
  # platforms. This fit converges from any start between about 1.05 and 1.75.
  d <- two_control()
  fit <- rc_powerlaw2(discharge, stage, data = d, breakpoint_range = c(1, 2), breakpoint_start = 1.5)
  expect_equal(fit$curve_parameters[["k"]], 1.5, tolerance = 0.02)
  fit2 <- rc_powerlaw2(discharge, stage, data = d, breakpoint_start = 1.3, breakpoint_range = c(1, 2))
  expect_equal(fit2$settings$breakpoint_range, c(1, 2))
  expect_equal(fit2$curve_parameters[["k"]], fit$curve_parameters[["k"]], tolerance = 1e-4)
  expect_error(
    rc_powerlaw2(
      discharge,
      stage,
      data = d,
      breakpoint_start = 3,
      breakpoint_range = c(1, 2)
    ),
    "within `breakpoint_range`"
  )
  expect_error(
    rc_powerlaw2(discharge, stage, data = d, breakpoint_range = c(-5, 2)),
    "at least 3"
  )
})

test_that("breakpoint_start must leave three gaugings in each segment", {
  expect_error(
    rc_powerlaw2(Q, H, data = sauze(), breakpoint_start = min(sauze()$H)),
    "at least 3"
  )
})

test_that("two-segment fits keep measurement_sd for the bootstrap", {
  d <- sauze()
  fit <- rc_powerlaw2(Q, H, data = d, measurement_sd = uQ, breakpoint_start = 1)
  expect_equal(fit$settings$variance$values, d$uQ^2)
})

test_that("measurement_sd stays aligned when gaugings are dropped", {
  d <- sauze()
  w <- d$uQ^2
  d$Q[5] <- NA
  fit <- suppressMessages(rc_powerlaw2(
    Q,
    H,
    data = d,
    na_action = "drop",
    measurement_sd = uQ,
    breakpoint_start = 1
  ))
  expect_equal(fit$settings$variance$values, w[-5])
  # and the bootstrap, which resamples them, still runs
  b <- suppressWarnings(
    boot_limits(fit, new_stage = 2, conflev = 0.9, settings = method_boot(B = 5))
  )
  expect_equal(nrow(b), 1L)
})

# -- delta ---------------------------------------------------------------------

test_that("delta prediction limits under each weighting", {
  for (wc in c("const", "prop")) {
    fit <- sauze_fit("replace", wc)
    p <- predict(fit, new_stage = c(1, 3), conflev = 0.95, predlev = 0.95)
    expect_true(all(p$pi_lwr < p$ci_lwr & p$ci_upr < p$pi_upr), info = wc)
  }
})

# -- boot ----------------------------------------------------------------------

test_that("boot prediction limits under each weighting", {
  for (wc in c("const", "prop", "known")) {
    fit <- sauze_fit("replace", wc)
    p <- suppressWarnings(
      boot_limits(fit, new_stage = c(1, 3), conflev = 0.9, predlev = 0.9,
                       settings = method_boot(B = 10))
    )
    expect_named(p, c("stage", "fit", "ci_lwr", "ci_upr", "pi_lwr", "pi_upr"))
    expect_true(all(p$pi_lwr < p$fit & p$fit < p$pi_upr), info = wc)
    expect_lte(attr(p, "B_success"), 10L)
  }
})

test_that("boot refuses a fit whose measurement_sd it cannot resample", {
  fit <- sauze_fit("replace", "known")
  fit$settings$variance$values <- NULL
  expect_error(boot_limits(fit, new_stage = 2, settings = method_boot(B = 5)), "measurement_sd")
})

test_that("boot warns when too few resamples converge", {
  fit <- sauze_fit("replace", "const")
  # corrupt the arguments so that every refit fails
  fit$settings$breakpoint_start <- -100
  expect_warning(
    p <- boot_limits(fit, new_stage = 2, conflev = 0.9, settings = method_boot(B = 3, max_tries_factor = 1)),
    "0 of the 3"
  )
  expect_equal(attr(p, "B_success"), 0L)
})

# -- starting breakpoints --------------------------------------------------------

test_that("with measurement_sd, the search recorded is a whole one", {
  # the rounds start from the breakpoint of the round before, and used to
  # leave that one start as the record
  fit <- rc_powerlaw2(Q, H, data = sauze(), combine = "add", measurement_sd = uQ)
  s <- fit$breakpoint_search
  expect_equal(nrow(s), 10L)
  expect_equal(fit$curve_parameters[["k"]], s$k[which.min(s$loss)])
  expect_null(fit$settings$breakpoint_start)
})

test_that("by default, starting breakpoints span the search range", {
  d <- two_control()
  fit <- rc_powerlaw2(discharge, stage, data = d)
  s <- fit$breakpoint_search
  expect_named(s, c("start", "k", "loss"))
  expect_equal(nrow(s), 10L)
  hs <- sort(d$stage)
  expect_true(all(s$start > hs[3] & s$start < hs[length(hs) - 2]))
  expect_null(fit$settings$breakpoint_start)
  # the fit kept has the smallest loss of those that succeeded
  expect_equal(fit$curve_parameters[["k"]], s$k[which.min(s$loss)])
  expect_equal(fit$curve_parameters[["k"]], 1.5, tolerance = 0.02)
})

test_that("breakpoint_range sets the range the default starts span", {
  fit <- rc_powerlaw2(discharge, stage, data = two_control(), breakpoint_range = c(1, 2))
  expect_true(all(fit$breakpoint_search$start > 1 & fit$breakpoint_search$start < 2))
  expect_equal(fit$curve_parameters[["k"]], 1.5, tolerance = 0.02)
})

test_that("a vector of starting breakpoints is tried in turn", {
  fit <- rc_powerlaw2(discharge, stage, data = two_control(), breakpoint_start = c(1.2, 1.4, 1.6))
  expect_equal(fit$breakpoint_search$start, c(1.2, 1.4, 1.6))
  expect_equal(fit$settings$breakpoint_start, c(1.2, 1.4, 1.6))
})

test_that("starts that fail are recorded and passed over", {
  skip_if_not_installed("RBaM")
  d <- RBaM::SauzeGaugings
  # from starting breakpoints of 1.95 and above this fit used to fail: the
  # fit with variances held, which each round of a `measurement_sd` fit is
  fit <- rc_powerlaw2(Q, H, data = d, variance = var_fixed(d$uQ^2),
                     breakpoint_range = c(1.5, 2.5))
  expect_true(anyNA(fit$breakpoint_search$k))
  expect_equal(fit$curve_parameters[["k"]], 1.62, tolerance = 0.01)
})

test_that("a fit that fails from every start is an error", {
  expect_error(
    rc_powerlaw2(
      discharge,
      stage,
      data = thompson,
      nls_control = stats::nls.control(maxiter = 1)
    ),
    "failed from every starting breakpoint"
  )
})

test_that("fits are compared on the loss they minimise", {
  discharge <- c(1, 2, 3, 4)
  # fixed weights: the weighted residual sum of squares
  expect_equal(
    fit_loss(discharge, discharge + 0.1, w = rep(2, 4), variance_type = "const"),
    2 * 4 * 0.01
  )
  # proportional: the negative Gamma quasi-likelihood, smallest at mu = y
  at_data <- fit_loss(discharge, discharge, w = NULL, variance_type = "prop")
  expect_equal(at_data, sum(1 + log(discharge)))
  expect_lt(at_data, fit_loss(discharge, discharge * 1.1, NULL, "prop"))
  expect_lt(at_data, fit_loss(discharge, discharge * 0.9, NULL, "prop"))
})


test_that("the add form's upper starting values never fail", {
  # a gauging exactly at the starting breakpoint is not logged
  above <- tibble::tibble(stage = c(2, 2.5, 3), discharge = c(50, 90, 150))
  start <- add_upper_start(above, k_start = 2, a1 = 10, b1 = 1.5, c1 = 0)
  expect_true(all(is.finite(unlist(start))))
  # fewer than two gaugings with a positive excess: start from the lower
  # power law instead of fitting a line
  low <- tibble::tibble(stage = c(2.2, 2.5, 3), discharge = c(10, 20, 80))
  expect_equal(
    add_upper_start(low, k_start = 2, a1 = 10, b1 = 1.5, c1 = 0),
    list(a2 = 10, b2 = 1.5)
  )
})

test_that("a starting breakpoint at a gauged stage works under add", {
  d <- sauze()
  at_gauging <- sort(d$H)[length(d$H) - 3]
  fit <- rc_powerlaw2(
    Q,
    H,
    data = d,
    combine = "add",
    breakpoint_start = at_gauging,
    variance = "const"
  )
  expect_true(is.finite(fit$curve_parameters$k))
})
