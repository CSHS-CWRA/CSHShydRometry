set.seed(1)

# Bayesian fits. They need BaM, a separate download, so they are skipped
# where it is absent (on CRAN and in continuous integration).

sauze_priors <- function() {
  priors_2seg(
    lower = control_powerlaw(
      activation = prior_uniform(-1.5, 0),
      coefficient = prior_lognormal(log(50), 1),
      exponent = prior_normal(1.5, 0.05)
    ),
    upper = control_powerlaw(
      activation = prior_normal(1, 1),
      coefficient = prior_lognormal(log(100), 1),
      exponent = prior_normal(1.67, 0.05)
    )
  )
}

test_that("the curve computed here is the one BaM computes", {
  skip_if_not(bam_available())
  pars <- data.frame(a1 = 50, b1 = 1.5, c1 = -0.5, a2 = 100, b2 = 1.67, k = 1)
  stage <- seq(-1, 5, by = 0.25)
  bam <- function(control_matrix) {
    p <- function(name, value) RBaM::parameter(name, value)
    model <- RBaM::model(
      ID = "BaRatin",
      nX = 1,
      nY = 1,
      par = list(p("k1", -0.5), p("a1", 50), p("c1", 1.5), p("k2", 1), p("a2", 100), p("c2", 1.67)),
      xtra = RBaM::xtraModelInfo(object = control_matrix)
    )
    workspace <- normalizePath(withr::local_tempdir())
    RBaM::runModel(workspace, model, X = data.frame(stage), stout = NULL)[[1]]
  }
  growing <- pars
  growing$c2 <- growing$k
  expect_equal(
    bayes_curve(growing, stage, "growing")[1, ],
    bam(rbind(c(1, 0), c(1, 1))),
    tolerance = 1e-4
  )
  # under "replace" the upper offset follows from continuity at k
  replace <- pars
  replace$c2 <- 1 - (50 * 1.5^1.5 / 100)^(1 / 1.67)
  expect_equal(
    bayes_curve(replace, stage, "replace")[1, ],
    bam(rbind(c(1, 0), c(0, 1))),
    tolerance = 1e-4
  )
})

test_that("a two-segment Bayesian fit has the parts of any fit", {
  skip_if_not(bam_available())
  d <- RBaM::SauzeGaugings
  expect_no_message(
    fit <- rc_powerlaw2_bayes(
      Q,
      H,
      data = d,
      priors = sauze_priors(),
      variance = var_spec(d$uQ^2) + var_linear()
    )
  )
  expect_s3_class(fit, c("rc_powerlaw2_bayes", "rc_bayes", "rating_curve"), exact = TRUE)
  expect_named(coef(fit), c("a1", "a2", "b1", "b2", "c1", "c2", "k"))
  expect_named(
    fit$draws,
    c("a1", "b1", "c1", "a2", "b2", "c2", "k", "g1", "g2", "log_posterior")
  )
  expect_equal(nrow(fit$draws), 500)
  # the estimates are the draw with the highest posterior density
  best <- fit$draws[which.max(fit$draws$log_posterior), ]
  expect_equal(fit$curve_parameters$k, best$k)
  expect_equal(fit$variance$scatter_sd, c(g1 = best$g1, g2 = best$g2))
  # in the region of the least-squares fit
  ls <- rc_powerlaw2(Q, H, data = d, variance = var_spec(d$uQ^2) + var_linear())
  at <- c(0, 1, 3, 5)
  expect_equal(predict(fit, new_stage = at)$fit, predict(ls, new_stage = at)$fit, tolerance = 0.1)

  p <- predict(fit, new_stage = c(at, NA), conflev = 0.95, predlev = 0.95, pred_sd = TRUE)
  expect_named(p, c("stage", "fit", "ci_lwr", "ci_upr", "pi_lwr", "pi_upr", "pred_sd"))
  expect_true(all(is.na(p[5, -1])))
  ok <- p[1:4, ]
  expect_true(all(ok$pi_lwr < ok$ci_lwr & ok$ci_lwr < ok$ci_upr & ok$ci_upr < ok$pi_upr))
  expect_true(all(ok$pred_sd > 0))
  expect_equal(fitted(fit), predict(fit, new_stage = d$H)$fit)
  expect_equal(length(residuals(fit, type = "percentile")), nrow(d))
  expect_error(predict(fit, method = "boot"), class = "rlib_error_dots_nonempty")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_no_error(plot(fit, conflev = 0.95, predlev = 0.95))
})

test_that("default priors are announced, and give a fit like least squares", {
  skip_if_not(bam_available())
  expect_message(
    fit <- rc_powerlaw_bayes(discharge, stage, data = thompson, variance = "prop"),
    "Default priors used"
  )
  expect_s3_class(fit, "rc_powerlaw_bayes")
  expect_named(coef(fit), c("a", "b", "c"))
  expect_true(all(fit$draws$g1 == 0))
  ls <- rc_powerlaw(discharge, stage, data = thompson, variance = "prop")
  expect_equal(coef(fit), coef(ls), tolerance = 0.05)
  expect_equal(fit$variance$scatter_sd[["g2"]], ls$rse, tolerance = 0.2)
  at <- c(1, 3, 6)
  expect_equal(
    predict(fit, new_stage = at, conflev = 0.95, predlev = 0.95),
    predict(ls, new_stage = at, conflev = 0.95, predlev = 0.95),
    tolerance = 0.03
  )
})

test_that("the growing form fits, with the upper offset at the breakpoint", {
  skip_if_not(bam_available())
  d <- RBaM::SauzeGaugings
  fit <- rc_powerlaw2_bayes(Q, H, data = d, priors = sauze_priors(), combine = "growing", variance = "linear")
  expect_equal(fit$draws$c2, fit$draws$k)
  expect_equal(fit$settings$combine, "growing")
})

test_that("what BaM cannot fit is refused, and its failures are reported", {
  d <- data.frame(Q = c(1, 2, 4, 7, 11, 16, 22, 29), H = 1:8)
  expect_error(rc_powerlaw2_bayes(Q, H, data = d, combine = "add"), "growing")
  expect_error(rc_powerlaw_bayes(Q, H, data = d, variance = "power"), "var_power")
  expect_error(rc_powerlaw_bayes(Q, H, data = d, variance = var_spec(1:8)), "alone")
  expect_error(rc_powerlaw_bayes(Q, H, data = d, priors = list(k = 1)), "Not `k`")
  expect_error(rc_powerlaw_bayes(Q, H, d), class = "rlib_error_dots_nonempty")
  skip_if_not(bam_available())
  # a prior that rules out every positive coefficient
  impossible <- list(a = prior_uniform(-2, -1), b = 1.5, c = 0)
  expect_error(
    rc_powerlaw_bayes(Q, H, data = d, priors = impossible),
    "BaM did not return a posterior sample"
  )
})

test_that("a breakpoint the gaugings do not locate is warned of", {
  skip_if_not(bam_available())
  d <- RBaM::SauzeGaugings
  set.seed(1)
  few <- d[sort(sample(nrow(d), 12)), ]
  expect_warning(
    expect_warning(
      fit <- rc_powerlaw2_bayes(
        Q,
        H,
        data = few,
        priors = list(k = prior_flat()),
        variance = "prop"
      ),
      "Give a prior for `k`"
    ),
    "dropped"
  ) |>
    suppressMessages()
  expect_true(all(vapply(fit$draws, function(x) all(is.finite(x)), logical(1))))
})

test_that("the number of draws can be set, and set.seed() governs the fit", {
  skip_if_not(bam_available())
  fit <- function(...) {
    suppressMessages(
      rc_powerlaw_bayes(discharge, stage, data = thompson, ...)$draws
    )
  }
  set.seed(3)
  one <- fit(n_draws = 120)
  expect_equal(nrow(one), 120)
  # carrying on from the same stream gives other draws
  expect_false(identical(fit(n_draws = 120), one))
  set.seed(3)
  expect_identical(fit(n_draws = 120), one)
  set.seed(4)
  expect_false(identical(fit(n_draws = 120), one))
  expect_error(fit(n_draws = 0), "n_draws")
})

test_that("a mixture's quantile is found exactly", {
  # one draw: a normal distribution
  mu <- matrix(c(10, 20), nrow = 1)
  sd <- matrix(c(1, 3), nrow = 1)
  expect_equal(mixture_quantile(mu, sd, 0.975), qnorm(0.975, c(10, 20), c(1, 3)))
  # two equal, well separated draws: the lower one's upper tail
  mu <- matrix(c(0, 100), ncol = 1)
  sd <- matrix(1, nrow = 2, ncol = 1)
  expect_equal(mixture_quantile(mu, sd, 0.25), qnorm(0.5), tolerance = 1e-6)
})
