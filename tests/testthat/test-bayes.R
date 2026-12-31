set.seed(1)

# Bayesian fits. They need BaM, a separate download, so they are skipped
# where it is absent (on CRAN and in continuous integration).

sauze_lower <- control_generic(
  activation = prior_uniform(-1.5, 0),
  coefficient = prior_lognormal(log(50), 1),
  exponent = prior_normal(1.5, 0.05)
)
sauze_upper <- control_generic(
  activation = prior_normal(1, 1),
  coefficient = prior_lognormal(log(100), 1),
  exponent = prior_normal(1.67, 0.05)
)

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
  # with priors that say something the sampler settles: no warning
  expect_no_condition(
    fit <- rc_powerlaw2_bayes(
      Q,
      H,
      data = d,
      measurement_sd = uQ,
      variance = var_linear(),
      control_lower = sauze_lower,
      control_upper = sauze_upper
    )
  )
  expect_s3_class(fit, c("rc_powerlaw2_bayes", "rc_bayes", "rating_curve"), exact = TRUE)
  # by segment, as the least-squares fit orders them
  expect_named(coef(fit), c("a1", "b1", "c1", "a2", "b2", "c2", "k"))
  expect_named(
    fit$draws,
    c(
      "a1", "b1", "c1", "a2", "b2", "c2", "k", "intercept", "scale",
      "log_posterior", "chain"
    )
  )
  expect_equal(nrow(fit$draws), 1000)
  expect_equal(as.vector(table(fit$draws$chain)), rep(250, 4))
  # every sampled parameter is checked; the derived offset is not
  expect_named(fit$diagnostics, c("parameter", "rhat", "ess"))
  expect_setequal(
    fit$diagnostics$parameter,
    c("a1", "b1", "c1", "a2", "b2", "k", "intercept", "scale")
  )
  expect_true(all(fit$diagnostics$rhat < 1.05 & fit$diagnostics$ess >= 100))
  # the estimates are the draw with the highest posterior density
  best <- fit$draws[which.max(fit$draws$log_posterior), ]
  expect_equal(fit$curve_parameters$k, best$k)
  expect_equal(
    fit$variance$scatter_sd,
    c(g1 = best$intercept, g2 = best$scale)
  )
  # in the region of the least-squares fit
  expect_equal(fit$gaugings$measurement_sd, d$uQ)
  ls <- rc_powerlaw2(
    Q,
    H,
    data = d,
    measurement_sd = uQ,
    variance = var_linear()
  )
  at <- c(0, 1, 3, 5)
  expect_equal(predict(fit, new_stage = at)$fit, predict(ls, new_stage = at)$fit, tolerance = 0.1)

  p <- predict(fit, new_stage = c(at, NA), conflev = 0.95, predlev = 0.95, include_pred_sd = TRUE)
  expect_named(p, c("stage", "fit", "ci_lwr", "ci_upr", "pi_lwr", "pi_upr", "pred_sd", "extrapolated"))
  expect_true(all(is.na(p[5, -1])))
  ok <- p[1:4, ]
  expect_true(all(ok$pi_lwr < ok$ci_lwr & ok$ci_lwr < ok$ci_upr & ok$ci_upr < ok$pi_upr))
  expect_true(all(ok$pred_sd > 0))
  # a new gauging's own uncertainty adds to the limits for it
  gauging <- predict(
    fit,
    new_stage = at,
    conflev = 0.95,
    predlev = 0.95,
    include_pred_sd = TRUE,
    new_measurement_sd = 20
  )
  expect_equal(gauging$pred_sd, sqrt(ok$pred_sd^2 + 20^2))
  expect_true(all(gauging$pi_lwr < ok$pi_lwr & ok$pi_upr < gauging$pi_upr))
  expect_equal(gauging[2:4], ok[2:4])
  expect_equal(fitted(fit), predict(fit, new_stage = d$H)$fit)
  expect_equal(length(residuals(fit, type = "percentile")), nrow(d))
  expect_error(predict(fit, method = "boot"), "no `method` to choose")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_no_error(plot(fit, conflev = 0.95, predlev = 0.95))
  expect_identical(plot_trace(fit), fit)
  expect_no_error(plot_trace(fit, hint = FALSE))
})

test_that("default priors are announced, and give a fit like least squares", {
  skip_if_not(bam_available())
  # priors that know nothing leave the sampler too much to learn
  expect_warning(
    expect_message(
      fit <- rc_powerlaw_bayes(
        discharge,
        stage,
        data = thompson,
        variance = "prop",
        control = control_generic()
      ),
      "Default priors used"
    ),
    "The sampler has not settled.*plot_trace"
  )
  expect_true(any(fit$diagnostics$rhat > 1.05))
  expect_setequal(fit$diagnostics$parameter, c("a", "b", "c", "scale"))
  expect_s3_class(fit, "rc_powerlaw_bayes")
  expect_named(coef(fit), c("a", "b", "c"))
  # proportional scatter has the one parameter
  expect_false(any(c("sd", "intercept") %in% names(fit$draws)))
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
  fit <- suppressWarnings(rc_powerlaw2_bayes(
    Q,
    H,
    data = d,
    date = as.Date("2020-01-01") + seq_len(nrow(d)),
    combine = "growing",
    variance = "linear",
    control_lower = sauze_lower,
    control_upper = sauze_upper,
    n_draws = 25
  ))
  expect_equal(fit$draws$c2, fit$draws$k)
  expect_equal(fit$settings$combine, "growing")
  expect_s3_class(fit$gaugings$date, "Date")
})

test_that("what BaM cannot fit is refused, and its failures are reported", {
  d <- data.frame(Q = c(1, 2, 4, 7, 11, 16, 22, 29), H = 1:8)
  expect_error(rc_powerlaw2_bayes(Q, H, data = d, combine = "add"), "growing")
  generic <- control_generic()
  expect_error(
    rc_powerlaw_bayes(Q, H, data = d, variance = "power", control = generic),
    "var_power"
  )
  expect_error(
    rc_powerlaw_bayes(Q, H, data = d, measurement_sd = -1, control = generic)
  )
  # a fit says what is known of its control, or that nothing is
  expect_error(rc_powerlaw_bayes(Q, H, data = d), "Give `control`")
  expect_error(
    rc_powerlaw2_bayes(
      Q,
      H,
      data = d,
      control_upper = control_generic(activation = prior_uniform(2, 6))
    ),
    "Give `control_lower`"
  )
  expect_error(
    rc_powerlaw_bayes(Q, H, data = d, control = list(k = 1)),
    "hydraulic control"
  )
  expect_error(rc_powerlaw_bayes(Q, H, d), class = "rlib_error_dots_nonempty")
  skip_if_not(bam_available())
  # a prior that rules out every positive coefficient
  impossible <- control_generic(
    activation = 0,
    coefficient = prior_uniform(-2, -1),
    exponent = 1.5
  )
  expect_error(
    rc_powerlaw_bayes(Q, H, data = d, control = impossible),
    "BaM did not return a posterior sample"
  )
})

test_that("a parameter given as a number is held at it", {
  skip_if_not(bam_available())
  fit <- suppressWarnings(suppressMessages(rc_powerlaw_bayes(
    discharge,
    stage,
    data = thompson,
    variance = "prop",
    control = control_generic(exponent = 1.5),
    n_draws = 13
  )))
  expect_true(all(fit$draws$b == 1.5))
  # that many from each of the four runs
  expect_equal(nrow(fit$draws), 52)
  expect_equal(as.vector(table(fit$draws$chain)), rep(13L, 4))
  # a parameter that is not sampled has nothing to check
  expect_setequal(fit$diagnostics$parameter, c("a", "c", "scale"))
  expect_equal(coef(fit)[["b"]], 1.5)
  expect_no_error(predict(fit, new_stage = 2, conflev = 0.9))
})

test_that("a Bayesian fit takes gaugings of no flow", {
  dry <- rbind(
    thompson[c("discharge", "stage")],
    tibble::tibble(discharge = 0, stage = 0.5)
  )
  # exact under var_prop(): flow below a stage with none is refused
  expect_error(
    rc_powerlaw_bayes(discharge, stage, data = dry, control = control_generic()),
    "one curve cannot hold both"
  )
  dry$discharge[1] <- -1
  expect_error(
    rc_powerlaw_bayes(discharge, stage, data = dry, control = control_generic()),
    "1 gauging has a negative discharge"
  )
  skip_if_not(bam_available())
  dry <- rbind(
    thompson[c("discharge", "stage")],
    tibble::tibble(discharge = 0, stage = -0.5)
  )
  set.seed(1)
  fit <- suppressMessages(rc_powerlaw_bayes(
    discharge,
    stage,
    data = dry,
    control = control_generic(exponent = prior_normal(1.6, 0.2)),
    n_draws = 100,
    progress = FALSE
  ))
  # the draws keep the offset at its stage or above
  expect_true(all(fit$draws$c > -0.501))
  expect_equal(nobs(fit), nrow(dry))
  expect_equal(predict(fit, new_stage = -0.5)$fit, 0, tolerance = 1e-6)
})

test_that("a two-segment Bayesian fit needs a prior for the breakpoint", {
  d <- data.frame(Q = c(1, 2, 4, 7, 11, 16, 22, 29), H = 1:8)
  expect_error(rc_powerlaw2_bayes(Q, H, data = d), "prior for the breakpoint")
  expect_error(
    rc_powerlaw2_bayes(Q, H, data = d, control_upper = control_generic()),
    "prior for the breakpoint.*prior_uniform"
  )
  # a control that knows the channel, and not where it takes over
  expect_error(
    rc_powerlaw2_bayes(
      Q,
      H,
      data = d,
      date = Sys.Date() + 1:8,
      control_upper = control_channel_rect(width = 30)
    ),
    "prior for the breakpoint"
  )
})

test_that("the sampler's checks tell settled draws from unsettled ones", {
  set.seed(1)
  settled <- matrix(rnorm(1000), 250, 4)
  ok <- sampler_check(settled)
  expect_equal(ok[["rhat"]], 1, tolerance = 0.01)
  expect_equal(ok[["ess"]], 1000, tolerance = 0.15)
  # two runs at one level and two at another
  apart <- settled + rep(c(0, 0, 3, 3), each = 250)
  expect_gt(sampler_check(apart)[["rhat"]], 1.5)
  # a run still drifting disagrees with itself
  expect_gt(sampler_check(settled + seq(0, 3, length.out = 250))[["rhat"]], 1.2)
  # draws that follow one another closely say little
  sticky <- vapply(
    1:4,
    function(i) as.numeric(arima.sim(list(ar = 0.98), 250)),
    numeric(250)
  )
  expect_lt(sampler_check(sticky)[["ess"]], 50)
  # an autoregression has a known effective size: n (1 - r) / (1 + r)
  ar <- vapply(
    1:4,
    function(i) as.numeric(arima.sim(list(ar = 0.5), 2000)),
    numeric(2000)
  )
  expect_equal(sampler_check(ar)[["ess"]], 8000 / 3, tolerance = 0.1)
  expect_identical(
    sampler_check(matrix(1:8, 2, 4)),
    c(rhat = NA_real_, ess = NA_real_)
  )
  expect_identical(sampler_check(matrix(5, 20, 4)), c(rhat = Inf, ess = 0))
})

test_that("a sampler that did not settle is warned of in plain words", {
  as_draws <- function(x) {
    tibble::tibble(a = as.vector(x), chain = rep(1:4, each = nrow(x)))
  }
  set.seed(1)
  settled <- matrix(rnorm(1000), 250, 4)
  expect_no_warning(out <- check_sampler(as_draws(settled), "a"))
  expect_named(out, c("parameter", "rhat", "ess"))
  expect_identical(out$parameter, "a")
  expect_warning(
    check_sampler(as_draws(settled + rep(c(0, 0, 3, 3), each = 250)), "a"),
    "has not settled: its separate runs disagree about `a`.*plot_trace"
  )
  # runs that agree, with too few draws between them
  set.seed(3)
  expect_warning(
    check_sampler(as_draws(matrix(rnorm(80), 20, 4)), "a"),
    "worth only about 86 independent ones for `a`"
  )
  expect_warning(
    check_sampler(as_draws(matrix(1:8, 2, 4)), "a"),
    "too few draws to check"
  )
  # chains left unequal, by draws dropped, are compared over their ends
  uneven <- as_draws(settled)[-(1:10), ]
  expect_no_warning(check_sampler(uneven, "a"))
})

test_that("plot_trace() is for Bayesian fits", {
  fit <- rc_powerlaw(discharge, stage, data = thompson)
  expect_error(plot_trace(fit), "is for Bayesian fits")
})

test_that("the number of draws can be set, and set.seed() governs the fit", {
  skip_if_not(bam_available())
  fit <- function(...) {
    suppressWarnings(suppressMessages(
      rc_powerlaw_bayes(
        discharge,
        stage,
        data = thompson,
        control = control_generic(),
        ...
      )$draws
    ))
  }
  set.seed(3)
  one <- fit(n_draws = 30)
  expect_equal(nrow(one), 120)
  # carrying on from the same stream gives other draws
  expect_false(identical(fit(n_draws = 30), one))
  set.seed(3)
  expect_identical(fit(n_draws = 30), one)
  set.seed(4)
  expect_false(identical(fit(n_draws = 30), one))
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

test_that("the runs go side by side or one after another, alike", {
  skip_if_not(bam_available())
  small <- function(...) {
    set.seed(4)
    suppressWarnings(suppressMessages(rc_powerlaw_bayes(
      discharge,
      stage,
      data = thompson,
      control = control_generic(exponent = 1.5),
      n_draws = 10,
      ...
    )))
  }
  fit <- small(progress = FALSE)
  # as where the processx package is not installed
  apart <- with_mocked_bindings(
    small(progress = FALSE),
    side_by_side = function() FALSE
  )
  expect_identical(apart$draws, fit$draws)
  expect_output(small(progress = TRUE), "100%")
  # printing shows the posterior's spread, the priors and the checks
  out <- capture.output(print(fit))
  expect_match(out, "Estimate +Post. SD", all = FALSE)
  # a parameter held at a number has no spread
  expect_match(out, "^b +1\\.500 *$", all = FALSE)
  expect_true("Priors:" %in% out)
  expect_match(out, "^Sampler: 40 draws from 4 runs", all = FALSE)
  # gaugings with a missing value are refused here too
  expect_error(
    rc_powerlaw_bayes(
      c(1, NA, 3, 4, 5),
      1:5,
      control = control_generic(),
      n_draws = 10
    ),
    "1 of 5 gaugings has a missing value"
  )
})
