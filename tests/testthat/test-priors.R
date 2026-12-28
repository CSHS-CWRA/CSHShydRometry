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
  expect_equal(quantile_of(d, c(0.05, 0.5, 0.95)), c(60, 75, 90))
  # geometrically centred: a lognormal, matched
  expect_no_message(d <- elicit(10, 40, middle = 20, family = "lognormal"))
  expect_equal(quantile_of(d, 0.5), 20)
  # skewed: no normal distribution has them
  expect_message(d <- elicit(0, 10, middle = 2, family = "normal"), "Consider another `family`")
  expect_equal(d$pars[["mean"]], 4)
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

  channel <- control_channel_rect(width = 30, slope = elicit(0.0005, 0.0015, family = "normal"), roughness = 25)
  a <- channel$coefficient$pars
  expect_equal(exp(a[["meanlog"]]), 25 * sqrt(0.001) * 30)
  # the coefficient goes as the square root of the slope
  expect_equal(a[["sdlog"]], 0.5 * prior_moments(elicit(0.0005, 0.0015, family = "normal"))[["sd"]] / 0.001)

  # all known exactly: a number
  expect_equal(control_orifice(area = 2, coef = 0.6)$coefficient, 0.6 * sqrt(2 * 9.81) * 2)
  # a right-angled notch, tan(45 degrees) = 1
  notch <- control_weir_vnotch(angle = 90, coef = 0.31)
  expect_equal(notch$coefficient, 0.31 * sqrt(2 * 9.81))
  # an uncertain angle widens the coefficient: d log tan(v/2) / d log v
  notch <- control_weir_vnotch(angle = prior_normal(90, 9), coef = 0.31)
  expect_equal(
    notch$coefficient$pars[["sdlog"]],
    0.1 * (pi / 2) / sin(pi / 2),
    tolerance = 1e-6
  )
})

test_that("a quantity not known leaves the coefficient flat", {
  flat <- prior_flat(positive = TRUE)
  expect_equal(control_channel_rect(width = 30, roughness = 25)$coefficient, flat)
  expect_equal(control_weir_rect()$coefficient, flat)
  expect_equal(control_powerlaw()$exponent, prior_uniform(0, 4))
  expect_equal(control_powerlaw()$activation, prior_flat())
  expect_error(control_powerlaw(exponent = NULL), "prior for `exponent`")
  expect_error(control_weir_rect(width = "wide"), "width")
  expect_error(control_weir_vnotch(angle = 200), "180")
  expect_output(print(control_weir_rect(width = 8)), "coefficient Lognormal")
})

test_that("priors are assembled by parameter, and checked", {
  lower <- control_weir_rect(activation = elicit(-1, 0, family = "normal"), width = 8)
  upper <- control_channel_rect(activation = elicit(0, 2, family = "normal"))
  p <- priors_2seg(lower, upper)
  expect_s3_class(p, "rc_priors")
  expect_identical(p$c1, lower$activation)
  expect_identical(p$k, upper$activation)
  expect_identical(p$a1, lower$coefficient)
  expect_identical(p$b2, upper$exponent)
  expect_equal(p$a2, prior_flat(positive = TRUE))
  expect_output(print(p), "a1 +Lognormal")
  expect_output(print(priors_1seg()), "b +Uniform\\(min = 0, max = 4\\)")
  expect_error(control_powerlaw(exponent = list(1)), "normal, lognormal or uniform")
})

test_that("priors left at their defaults are filled in and named", {
  expect_message(
    done <- complete_priors(priors_1seg(), c("a", "b", "c")),
    "Default priors used"
  )
  expect_equal(done$a, prior_flat(positive = TRUE))
  expect_equal(done$b, prior_uniform(0, 4))
  expect_equal(done$c, prior_flat())
  # parameters left out of a list get the same, the breakpoint included
  two <- c("a1", "b1", "c1", "a2", "b2", "k")
  expect_message(done <- complete_priors(list(b1 = 1.5), two), "k +flat")
  expect_equal(done$k, prior_flat())
  expect_equal(done$b1, 1.5)
  # none at its default, no message; a number holds a parameter fixed
  given <- list(a = prior_normal(50, 5), b = 1.67, c = elicit(0, 1, family = "normal"))
  expect_no_message(done <- complete_priors(given, c("a", "b", "c")))
  expect_equal(done$b, 1.67)
  expect_error(complete_priors(list(k = 1), c("a", "b", "c")), "Not `k`")
  expect_error(complete_priors(list(1, 2), c("a", "b", "c")), "must be named")
  expect_error(complete_priors(list(a = "wide"), c("a", "b", "c")), "prior for `a`")
  expect_error(complete_priors(list(a = NULL), c("a", "b", "c")), "prior for `a`")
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
