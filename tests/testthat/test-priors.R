quantile_of <- function(d, at) {
  switch(
    d$family,
    normal = qnorm(at, d$pars[[1]], d$pars[[2]]),
    lognormal = qlnorm(at, d$pars[[1]], d$pars[[2]])
  )
}

test_that("elicit() matches two percentiles exactly", {
  d <- elicit(60, 90, family = "normal")
  expect_equal(quantile_of(d, c(0.05, 0.95)), c(60, 90))
  d <- elicit(60, 90, levels = c(0.025, 0.5, 0.975), family = "normal")
  expect_equal(quantile_of(d, c(0.025, 0.975)), c(60, 90))
  d <- elicit(10, 40, family = "lognormal")
  expect_equal(d$family, "lognormal")
  expect_equal(quantile_of(d, c(0.05, 0.95)), c(10, 40))
})

test_that("elicit() with a middle fits three percentiles as nearly as it can", {
  # consistent with a normal distribution: matched, quietly
  expect_no_message(d <- elicit(60, 90, middle = 75, family = "normal"))
  expect_equal(quantile_of(d, c(0.05, 0.5, 0.95)), c(60, 75, 90), tolerance = 1e-5)
  # geometrically centred: a lognormal, matched
  expect_no_message(d <- elicit(10, 40, middle = 20, family = "lognormal"))
  expect_equal(quantile_of(d, 0.5), 20, tolerance = 1e-5)
  # skewed: no normal distribution has them
  expect_message(d <- elicit(0, 10, middle = 2, family = "normal"), "Consider another `family`")
  # the fit gives the four intervals probabilities nearer those stated
  # than the least-squares line through the values does (mean 4, sd 3.04)
  kl <- function(mean, sd) {
    stated <- c(0.05, 0.45, 0.45, 0.05)
    binned <- diff(c(0, pnorm(c(0, 2, 10), mean, sd), 1))
    sum(stated * log(stated / binned))
  }
  expect_lt(kl(d$pars[["mean"]], d$pars[["sd"]]), kl(4, 3.04))
  expect_equal(unname(d$pars), c(3.09, 3.03), tolerance = 0.01)
})

test_that("an elicited prior prints what was stated, and what it has", {
  off <- suppressMessages(elicit(15, 60, middle = 25, family = "lognormal"))
  expect_equal(off$stated, c("0.05" = 15, "0.5" = 25, "0.95" = 60))
  out <- capture.output(print(off))
  expect_match(out[2], "5% +50% +95%")
  expect_match(out[3], "stated +15.0 +25.0 +60.0")
  expect_match(out[4], "fitted +13.4 +26.7 +53.3")
  # two values are matched exactly, and the fitted row shows it
  exact <- capture.output(print(elicit(60, 90, family = "normal")))
  expect_length(exact, 4)
  expect_match(exact[3], "stated +60 +90")
  expect_match(exact[4], "fitted +60 +90")
  expect_length(capture.output(print(prior_normal(75, 9))), 1)
})

test_that("elicit() rejects what cannot be a distribution", {
  expect_error(elicit(5, 5, family = "normal"))
  expect_error(elicit(5, 1, family = "normal"))
  expect_error(elicit(1, 5, middle = 6, family = "normal"))
  expect_error(elicit(-1, 5, family = "lognormal"), "positive")
  expect_error(elicit(1, 5, levels = c(0, 0.5, 1), family = "normal"), "strictly between")
})

test_that("a control's coefficient follows its hydraulic formula", {
  weir <- control_weir_rect(activation = 0, width = elicit(6, 10, family = "normal"))
  expect_equal(weir$activation, 0)
  expect_equal(weir$exponent$pars, c(mean = 1.5, sd = 0.025))
  a <- weir$coefficient$pars
  expect_equal(exp(a[["meanlog"]]), 0.4 * sqrt(2 * 9.81) * 8)
  width_sd <- prior_moments(elicit(6, 10, family = "normal"))[["sd"]]
  expect_equal(a[["sdlog"]], sqrt((0.05 / 0.4)^2 + (width_sd / 8)^2))

  channel <- control_channel_rect(width = 30, slope = elicit(0.0005, 0.0015, family = "normal"), strickler = 25)
  a <- channel$coefficient$pars
  expect_equal(exp(a[["meanlog"]]), 25 * sqrt(0.001) * 30)
  # the coefficient goes as the square root of the slope
  expect_equal(a[["sdlog"]], 0.5 * prior_moments(elicit(0.0005, 0.0015, family = "normal"))[["sd"]] / 0.001)

  # all known exactly: a number
  expect_equal(control_orifice(area = 2, discharge_coef = 0.6)$coefficient, 0.6 * sqrt(2 * 9.81) * 2)
  # a right-angled notch, tan(45 degrees) = 1
  notch <- control_weir_vnotch(angle = 90, discharge_coef = 0.31)
  expect_equal(notch$coefficient, 0.31 * sqrt(2 * 9.81))
  # an uncertain angle widens the coefficient: d log tan(v/2) / d log v
  notch <- control_weir_vnotch(angle = prior_normal(90, 9), discharge_coef = 0.31)
  expect_equal(
    notch$coefficient$pars[["sdlog"]],
    0.1 * (pi / 2) / sin(pi / 2),
    tolerance = 1e-6
  )
})

test_that("a quantity not known leaves the coefficient flat", {
  flat <- prior_flat(positive = TRUE)
  expect_equal(control_channel_rect(width = 30, strickler = 25)$coefficient, flat)
  expect_equal(control_weir_rect()$coefficient, flat)
  expect_equal(control_generic()$exponent, prior_uniform(0, 4))
  expect_equal(control_generic()$activation, prior_flat())
  expect_error(control_generic(exponent = NULL), "prior for `exponent`")
  expect_error(control_weir_rect(width = "wide"), "width")
  expect_error(control_weir_vnotch(angle = 200), "180")
  expect_output(print(control_weir_rect(width = 8)), "coefficient Lognormal")
})

test_that("a curve's priors come from its controls, by parameter", {
  lower <- control_weir_rect(activation = elicit(-1, 0, family = "normal"), width = 8)
  upper <- control_channel_rect(activation = elicit(0, 2, family = "normal"))
  expect_message(
    p <- curve_priors(list(control_lower = lower, control_upper = upper)),
    "a2 flat, positive"
  )
  expect_named(p, c("a1", "b1", "c1", "a2", "b2", "k"))
  expect_identical(p$c1, lower$activation)
  expect_identical(p$k, upper$activation)
  expect_identical(p$a1, lower$coefficient)
  expect_identical(p$b2, upper$exponent)
  expect_output(print(new_priors(p)), "a1 +Lognormal")
  expect_error(control_generic(exponent = list(1)), "normal, lognormal or uniform")
  expect_error(
    curve_priors(list(control = list(a = 1))),
    "`control` must be a hydraulic control"
  )
})

test_that("priors left at their defaults are named", {
  expect_message(
    done <- curve_priors(list(control = control_generic())),
    "Default priors used"
  )
  expect_equal(done$a, prior_flat(positive = TRUE))
  expect_equal(done$b, prior_uniform(0, 4))
  expect_equal(done$c, prior_flat())
  # none at its default, no message; a number holds a parameter fixed
  given <- control_generic(
    activation = elicit(0, 1, family = "normal"),
    coefficient = prior_normal(50, 5),
    exponent = 1.67
  )
  expect_no_message(done <- curve_priors(list(control = given)))
  expect_equal(done$b, 1.67)
})

test_that("prior constructors check their parameters, and know their moments", {
  expect_error(prior_normal(0, 0), "positive")
  expect_error(prior_lognormal(0, -1), "positive")
  expect_error(prior_uniform(2, 1), "above")
  expect_output(print(prior_uniform(0, 4)), "Uniform\\(min = 0, max = 4\\)")
  expect_output(print(prior_flat()), "flat")
  set.seed(1)
  x <- rlnorm(2e5, 1, 0.5)
  expect_equal(
    prior_moments(prior_lognormal(1, 0.5)),
    c(mean = mean(x), sd = sd(x)),
    tolerance = 0.01
  )
  expect_equal(
    prior_moments(prior_uniform(2, 8)),
    c(mean = 5, sd = 6 / sqrt(12))
  )
})

test_that("the scatter's priors are flat, for the parameters it has", {
  flat <- prior_flat(positive = TRUE)
  expect_identical(scatter_priors("const"), list(sd = flat))
  expect_identical(scatter_priors("prop"), list(scale = flat))
  expect_identical(
    scatter_priors("linear"),
    list(intercept = flat, scale = flat)
  )
})


test_that("a channel's roughness is Strickler's or Manning's, by name", {
  slope <- elicit(0.0005, 0.0015, family = "normal")
  k <- control_channel_rect(width = 30, slope = slope, strickler = 25)
  n <- control_channel_rect(width = 30, slope = slope, manning = 1 / 25)
  expect_equal(n, k)
  # an uncertain n widens the coefficient as an uncertain K does
  n <- control_channel_rect(
    width = 30,
    slope = 0.001,
    manning = prior_normal(0.04, 0.004)
  )
  expect_equal(n$coefficient$pars[["sdlog"]], 0.1)
  expect_equal(exp(n$coefficient$pars[["meanlog"]]), sqrt(0.001) * 30 / 0.04)
  # one of them, by name, and not the other kind by mistake
  expect_error(control_channel_rect(0, 30, 0.001, 25), class = "rlib_error_dots_nonempty")
  expect_error(
    control_channel_rect(strickler = 25, manning = 0.04),
    "Exactly one of `strickler` or `manning`"
  )
  expect_error(control_channel_rect(strickler = 0.035), "Manning's n")
  expect_error(control_channel_parabolic(manning = 25), "Strickler")
  expect_error(
    control_channel_triangular(manning = prior_normal(30, 5)),
    "Strickler"
  )
})

test_that("an angle that looks like radians gives a warning", {
  expect_warning(control_weir_vnotch(angle = pi / 2), "degrees")
  expect_warning(
    control_channel_triangular(angle = prior_normal(1.5, 0.1)),
    "degrees"
  )
  expect_warning(control_weir_vnotch(angle = 2 * pi), "degrees")
  # below 10 degrees warns, as the help says
  expect_warning(control_weir_vnotch(angle = 7), "degrees")
  expect_no_warning(control_weir_vnotch(angle = 10))
  expect_no_warning(control_weir_vnotch(angle = 90))
})
