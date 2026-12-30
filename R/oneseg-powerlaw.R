# Power law fitted by least squares on the original scale.

#' Fit a power-law rating curve on the original scale
#'
#' Fits the power law \eqn{Q = a (h - c)^b} by nonlinear least squares on the
#' original scale of discharge, with the scatter of the gaugings modelled as
#' set by `variance`. The curve estimates the mean discharge at each stage.
#'
#' The fit needs somewhere to start. It starts with the offset a little
#' below the lowest gauging, and if it fails from there, tries once more
#' from the offset that suits the gaugings best on the log-log scale. If
#' that fails too, the error says what the gaugings show: most often that
#' they are too few, or cover too narrow a range of stage, to say where
#' the flow would stop. Giving `offset` is the cure where it is known.
#'
#' @section The offset:
#' \eqn{c} is the offset: for a single power law, the stage at which the flow
#' would stop. It is estimated unless it is given, through `offset`, say from
#' a survey of the control. A given offset is held fixed, so the limits from
#' [predict()] carry no uncertainty in it. Fixing it at the value estimated by
#' a first fit treats an estimate as known: the curve is the same, but the
#' limits are narrower than they should be.
#'
#' @param discharge <[`data-masking`][rlang::args_data_masking]> Discharge: a
#'   vector, or an expression evaluated in `data`, such as a column name.
#' @param stage <[`data-masking`][rlang::args_data_masking]> Stage: a vector,
#'   or an expression evaluated in `data`, such as a column name.
#' @param data Optional data frame in which `discharge` and `stage` are
#'   evaluated.
#' @param date Optionally, the date of each gauging: a vector of dates or
#'   date-times, or a column of `data`. It plays no part in the fit, and
#'   is kept with the gaugings, so that [plot_time()] can show residuals
#'   over time and [plot()][plot.rating_curve] can colour the gaugings by
#'   month.
#' @param na_action What to do with a gauging whose stage, discharge or
#'   `measurement_sd` is missing: `"error"` (the default) stops, and says
#'   how many there are; `"drop"` fits without them, and says so in a
#'   message.
#' @param measurement_sd <[`data-masking`][rlang::args_data_masking]> The
#'   standard deviation of the measurement error of each gauging's
#'   discharge, in the units of discharge: one value for every gauging or
#'   one for each. It may be an expression evaluated in `data`, such as a
#'   column name. With the default, 0, `variance` describes all of the
#'   scatter. See "Measurement uncertainty" in [variance].
#' @param ... Must be empty. Present so that every argument after it has
#'   to be named in full.
#' @param variance `r lifecycle::badge("experimental")` How the gaugings
#'   scatter about the curve, beyond any `measurement_sd`: `var_prop()`
#'   (or `"prop"`, the default), `var_const()` (or `"const"`),
#'   `var_linear()` (or `"linear"`) or `var_power()` (or `"power"`).
#'   `var_power()` with `measurement_sd` is an error, for now: a limit of
#'   [nlme::gnls()], which fits it. See [variance].
#' @param offset The offset, \eqn{c} in the formula: `NULL` (the default) to
#'   estimate it, or a known value, below every gauged stage with flow,
#'   to hold it fixed.
#' @param nls_control Settings for [stats::nls()], as from [stats::nls.control()].
#' @section Gaugings of no flow:
#' A gauging with a discharge of zero is used, and how depends on what the
#' variance scheme says of the scatter where there is no flow.
#'
#' * Under [var_prop()] and [var_power()], and in [rc_powerlaw_log()], the
#'   scatter is proportional to the flow, so at no flow there is none: the
#'   gauging is exact. The curve must give no flow at its stage, which
#'   puts the offset at or above it. If the gaugings with flow put the
#'   offset lower, it is held at that stage, and has no standard error, as
#'   when `offset` is given. The limits from [predict()] then carry no
#'   uncertainty in the offset either. That is too sure: the gauging says
#'   the flow stops at or above its stage, not exactly there, so the
#'   limits at low stages are narrower than they should be. A gauging with
#'   flow at or below a stage with none is then an error: one curve cannot
#'   hold both.
#' * Under [var_const()] and [var_linear()], and wherever
#'   `measurement_sd` is given, there is scatter at no flow too, so the
#'   gauging is one like any other. It draws the curve towards no flow at
#'   its stage, without holding it there, and a gauging with flow below it
#'   is no error.
#'
#' Either way the gauging is kept in the fit's `gaugings`, and drawn by
#' [plot()][plot.rating_curve]. [rc_powerlaw2()] uses such a gauging the
#' same way, for the offset of its lower segment; the Bayesian fits, as
#' their own help says.
#'
#' @return An `rc_powerlaw` object; see [rating_curve] for its contents.
#' @seealso [predict()][predict.rating_curve] for discharge at given stages,
#'   with confidence and prediction limits.
#' @examples
#' fit <- rc_powerlaw(discharge, stage, data = thompson)
#' predict(fit, new_stage = c(1, 3, 6), conflev = 0.95)
#'
#' # the same scatter at every flow, not scatter proportional to the flow
#' fit_const <- rc_powerlaw(discharge, stage, data = thompson, variance = "const")
#' predict(fit_const, new_stage = c(1, 3, 6), conflev = 0.95)
#'
#' # the offset known, say from a survey of the control
#' rc_powerlaw(discharge, stage, data = thompson, offset = -1.3)
#'
#' # the gaugings' reported uncertainties, where they have one: as
#' # standard deviations, they are half the percentage of the discharge
#' reported <- thompson[!is.na(thompson$uncertainty_pct), ]
#' rc_powerlaw(
#'   discharge,
#'   stage,
#'   data = reported,
#'   measurement_sd = uncertainty_pct / 100 * discharge / 2
#' )
#' @export
rc_powerlaw <- function(
  discharge,
  stage,
  ...,
  data = NULL,
  date = NULL,
  na_action = c("error", "drop"),
  measurement_sd = 0,
  variance = var_prop(),
  offset = NULL,
  nls_control = stats::nls.control(maxiter = 1000, tol = 1e-6)
) {
  ## error checks and warnings
  # discharge and stage may use columns of `data`, or be vectors
  check_data_not_first(rlang::enquo(discharge), "rc_powerlaw")
  rlang::check_dots_empty()
  checkmate::assert_data_frame(data, null.ok = TRUE)
  rlang::check_required(discharge)
  rlang::check_required(stage)
  discharge <- rlang::eval_tidy(rlang::enquo(discharge), data)
  stage <- rlang::eval_tidy(rlang::enquo(stage), data)
  measurement_sd <- rlang::eval_tidy(rlang::enquo(measurement_sd), data)
  date <- rlang::eval_tidy(rlang::enquo(date), data)
  if (!is.null(date)) {
    return(fit_keeping_dates(rc_powerlaw, as.list(environment())))
  }
  checkmate::assert_numeric(discharge, min.len = 1L)
  checkmate::assert_numeric(stage, len = length(discharge))
  checkmate::assert_number(offset, null.ok = TRUE, finite = TRUE)
  checkmate::assert_list(nls_control, names = "named")
  # the variance scheme, with the measurement uncertainties of the
  # gaugings that remain
  na_action <- rlang::arg_match(na_action)
  measurement_sd <- check_measurement_sd(measurement_sd, length(discharge))
  keep <- usable_gaugings(discharge, stage, measurement_sd, na_action)
  weighting <- resolve_variance(
    variance,
    keep = keep,
    fitter = "rc_powerlaw",
    power_ok = TRUE,
    measurement_sd = measurement_sd
  )
  discharge <- discharge[keep]
  stage <- stage[keep]
  check_discharge(discharge)
  check_enough_gaugings(
    sum(discharge > 0, na.rm = TRUE),
    if (is.null(offset)) 3L else 2L
  )
  if (has_scatter(weighting)) {
    return(fit_with_scatter(
      rc_powerlaw,
      discharge,
      stage,
      variance = weighting,
      settings = list(offset = offset, nls_control = nls_control)
    ))
  }
  # as given, for refitting; `weighting` may gain an estimate below
  wts_given <- weighting
  wts_code <- weighting$type
  # the engine fits with weights, the reciprocals of the variances
  wts <- if (weighting$type == "spec") 1 / weighting$values

  ## remove missing observations
  qh <- drop_incomplete(discharge, stage)
  discharge <- qh$discharge
  stage <- qh$stage
  flowing <- discharge > 0
  if (any(!flowing) && wts_code %in% c("prop", "power")) {
    # the scatter vanishes with the flow: a gauging of no flow is exact
    return(fit_above_no_flow(
      rc_powerlaw,
      discharge,
      stage,
      settings = list(
        variance = wts_given,
        offset = offset,
        nls_control = nls_control
      )
    ))
  }
  if (!is.null(offset) && offset >= min(stage[flowing])) {
    stop(
      "`offset` must be below every gauged stage with flow.",
      call. = FALSE
    )
  }

  ## the curve, which gives no flow at or below the offset; a given offset
  ## enters it as a number, not a parameter
  formula <- if (is.null(offset)) {
    discharge ~ a * pmax(stage - c, 0)^b
  } else {
    eval(bquote(discharge ~ a * pmax(stage - .(offset), 0)^b))
  }

  ## Fit from a starting offset. The other starting values come from a
  ## straight line on the log-log scale, among the gaugings with flow.
  fit_from <- function(cstart) {
    start_lm <- stats::lm(
      log(discharge[flowing]) ~ log(stage[flowing] - cstart)
    )
    astart <- unname(exp(start_lm$coefficients[1]))
    bstart <- unname(start_lm$coefficients[2])
    start <- list(a = astart, b = bstart)
    if (is.null(offset)) {
      start$c <- cstart
    }
    irls <- NULL

    # use nls to determine optimal parameters - no weights or specified weights
    if (wts_code %in% c("const", "spec")) {
      if (wts_code == "const") {
        wts <- rep(1, length(discharge))
      }
      checkmate::assert_numeric(
        wts,
        len = length(discharge),
        .var.name = "wts"
      )
      mod_nls <- stats::nls(
        formula,
        data = data.frame(discharge = discharge, stage = stage),
        weights = wts,
        start = start,
        control = nls_control
      )
    } else {
      # proportional weights, by iterative reweighting from the log-log curve;
      # under var_power() this is the starting point for estimating the power
      rounds <- if (wts_code == "prop") weighting else var_prop()
      fit_fun <- function(wts, start) {
        stats::nls(
          formula,
          data = data.frame(discharge = discharge, stage = stage, wts = wts),
          weights = wts,
          start = start,
          control = nls_control
        )
      }
      res <- reweight_in_rounds(
        fit_fun,
        yp = astart * (stage - cstart)^bstart,
        start = start,
        tol = rounds$tol,
        maxiter = rounds$maxiter
      )
      mod_nls <- res$model
      wts <- res$weights
      irls <- res$irls
      if (wts_code == "power") {
        # estimate the power with the curve, by generalised least squares
        mod_nls <- nlme::gnls(
          formula,
          data = data.frame(discharge = discharge, stage = stage),
          start = as.list(stats::coef(mod_nls)),
          weights = weighting$varfunc,
          control = nlme::gnlsControl(maxIter = 1e5, minScale = 1e-5)
        )
        weighting$exponent <- unname(stats::coef(
          mod_nls$modelStruct$varStruct,
          unconstrained = FALSE
        ))
        wts <- 1 / as.numeric(stats::fitted(mod_nls))^(2 * weighting$exponent)
        irls <- NULL
      }
    }
    list(model = mod_nls, weights = wts, irls = irls, variance = weighting)
  }
  res <- fit_from_offsets(
    fit_from,
    discharge[flowing],
    stage[flowing],
    offset
  )
  mod_nls <- res$model
  wts <- res$weights
  irls <- res$irls
  weighting <- res$variance
  mod_sum <- summary(mod_nls)
  coefs <- stats::coef(mod_nls)
  c <- if (is.null(offset)) coefs[["c"]] else offset

  qh <- tibble::as_tibble(qh)
  outlist <- list(
    call = sys.call(),
    gaugings = qh,
    curve_parameters = list(a = coefs[["a"]], b = coefs[["b"]], c = c),
    settings = list(variance = wts_given, offset = offset, nls_control = nls_control),
    weights_used = wts,
    irls = irls,
    variance = weighting,
    rse = mod_sum$sigma,
    model = mod_nls
  )
  structure(outlist, class = c("rc_powerlaw", "rating_curve"))
}


#' Predict discharge from a rating curve
#'
#' Evaluates a fitted rating curve at the stages given and, optionally,
#' adds confidence limits, prediction limits and the prediction standard
#' deviation. It works the same way for every kind of fit: call
#' `predict(fit, ...)`, and R picks the method for the fit's class.
#'
#' @section What the prediction limits include:
#' Confidence limits hold the uncertainty of the curve. Prediction limits
#' add the scatter that the fit's variance scheme describes: the scatter
#' of a gauging about the curve, beyond any `measurement_sd` the fit was
#' given.
#'
#' `new_measurement_sd` is the standard deviation of the measurement
#' error of a new gauging: the difference between the discharge it
#' measures and the river's discharge at the time. It is added, as a
#' variance, to the prediction limits and to `pred_sd`; [residuals()]
#' takes it too, for gaugings already made. It changes nothing unless
#' `predlev` or
#' `include_pred_sd` asks for one of the two. For [rc_powerlaw_log()],
#' which works on the log scale, it is taken to that scale approximately,
#' as a fraction of the fitted discharge.
#'
#' @section Choosing a method:
#' The default, `"delta"`, gives the fit's own analytic limits. For the
#' power laws it approximates the curve by a straight line in its
#' parameters about the estimates. It is fast, and good with plenty of
#' gaugings.
#'
#' For a two-segment curve the delta method **is not reliable near the
#' breakpoint**. The curve has a corner at `stage = k`, so the
#' approximation switches form there and the limits jump: on one fitted
#' curve the band widened from 29 to 242 m^3 s^-1 across the breakpoint.
#' Limits that jump like that cannot both be right, and those just above
#' the breakpoint should not be relied on. The bootstrap's band has no
#' such jump, because each resample has a breakpoint of its own. Away
#' from the breakpoint the delta method behaves normally. So use
#' `"delta"` for a quick look or where the breakpoint is not of interest,
#' and `"boot"` where the limits there matter. A breakpoint given to the
#' fit as known, with `breakpoint`, leaves no corner to estimate, and the
#' delta method is then sound on both sides of it.
#'
#' (A third approach, drawing parameter vectors from their asymptotic
#' normal distribution and pushing each draw through the model, was tried
#' for two-segment curves and dropped. When a segment is poorly identified,
#' as the lower segment at Sauze is, the draws too often land on impossible
#' curves, and the limits are meaningless.)
#'
#' @section The bootstrap:
#' `method = "boot"`, or [method_boot()] with settings of your own,
#' resamples the gaugings with replacement, refits the
#' curve to each resample with the arguments the fit was made with, and
#' summarises the spread of the refitted curves. For a two-segment curve
#' each refit repeats the search over starting breakpoints. Where the fit
#' was given `measurement_sd`, each gauging's is resampled along with it. A
#' resample fails if its fit errors or its reweighting does not converge;
#' failed resamples are redrawn, up to `B * max_tries_factor` attempts in
#' all. The number of resamples that fitted is recorded in
#' `attr(, "B_success")`. With `method_boot(type = "parametric")` each
#' resample keeps the gauged stages, and draws its discharges from the
#' fitted model instead; see [method_boot()].
#'
#' Confidence limits are the pointwise percentiles of the refitted curves,
#' so they need no straight-line approximation of the curve and no
#' assumption that the scatter is normal. Prediction limits, and `pred_sd`,
#' add the scatter of a new gauging, from the fit's variance scheme and
#' residual standard error, to the spread of the refitted curves, and use
#' the t distribution on the fit's residual degrees of freedom, on the
#' scale the model is fitted on. They still assume normal scatter.
#'
#' The bootstrap costs a refit for each resample, and with few gaugings the
#' resamples are a coarse picture of the sampling variation, so its limits
#' are not automatically the better ones. Under [var_power()] each refit
#' estimates the power again, which is slow. For [rc_loess()] with
#' `extrapolate = FALSE`, a resample has no curve beyond its own gaugings,
#' so limits near the ends of the gauged range rest on fewer resamples.
#'
#' @section What the limits assume:
#' Prediction limits, from either method, use the t distribution, so they
#' assume the scatter of the gaugings about the curve is normal (on the log
#' scale, for [rc_powerlaw_log()]), with the spread the variance scheme
#' describes. If the scatter is skewed or has heavy tails, they can miss,
#' especially at high levels such as 0.99. Check the residuals before
#' relying on them. Delta-method confidence limits depend on this only
#' mildly, because estimates average over many gaugings; bootstrap
#' confidence limits do not depend on it.
#'
#' Even when the scatter is normal, most delta-method limits are
#' approximations: a 95% interval covers the truth roughly, not exactly,
#' 95% of the time. That is because the curve is nonlinear in its
#' parameters and is approximated by a straight line about the estimates,
#' because the weights are themselves estimated from the fit (under
#' [var_prop()] and [var_power()]), or, for [rc_loess()], because of the
#' smoother's approximations. The approximation is good with plenty of
#' gaugings, and poorer with few, beyond the range of the gaugings, or
#' near the breakpoint of a two-segment curve. The limits are exact only
#' for fits that are linear in their parameters with weights fixed in
#' advance: [rc_poly()] with [var_const()], and [rc_powerlaw_log()] with
#' `offset` given.
#'
#' @section Below the offset:
#' A power law carries no flow at or below its offset, so the discharge
#' predicted there is zero. With `method = "delta"` the confidence limits
#' are zero as well, and the prediction limits are those of a gauging
#' about no flow: zero where the scatter is proportional to the flow, and
#' as wide as the scatter where it is constant. With `method = "boot"`,
#' and for the Bayesian fits, each resample or draw has an offset of its
#' own, so the limits allow for the flow starting lower than estimated.
#'
#' @section Bayesian fits:
#' For [rc_powerlaw_bayes()] and [rc_powerlaw2_bayes()] the columns are
#' the same, and come from the posterior draws kept on the fit. `fit` is
#' the curve at the posterior mode. `ci_lwr` and `ci_upr` are a credible
#' interval for the curve: the percentiles, at each stage, of the curves
#' the draws give. `pi_lwr` and `pi_upr` are percentiles of the posterior
#' predictive distribution of a gauging, which adds the scatter each draw
#' estimates to its curve, and `pred_sd` is that distribution's standard
#' deviation. `new_measurement_sd` adds a new gauging's measurement error
#' to the scatter of every draw. There is no `method` to choose,
#' and no straight-line approximation or t distribution behind the limits;
#' they are as good as the draws, of which there are 1000 by default.
#'
#' @param object A fit from [rc_powerlaw()], [rc_powerlaw_log()],
#'   [rc_poly()], [rc_loess()], [rc_powerlaw2()], [rc_powerlaw_bayes()]
#'   or [rc_powerlaw2_bayes()].
#' @param ... Must be empty. Present so that every argument after it has
#'   to be named in full, and a misspelt one is an error, not silently
#'   ignored.
#' @param new_stage <[`data-masking`][rlang::args_data_masking]> Stages at
#'   which to predict discharge: a vector, or an expression evaluated in
#'   `new_data`, such as a column name. If `NULL`, a grid
#'   of 1000 equally spaced stages spanning the gauged range is used. A
#'   stage that is `NA` gives a row of `NA`s, so there is a row for each
#'   stage given. A stage at or below the offset of a power law gives a
#'   discharge of zero; see "Below the offset".
#' @param new_data Optional data frame in which `new_stage` and
#'   `new_measurement_sd` are evaluated.
#' @param conflev The level of the confidence limits, which are for the
#'   curve: a number between 0 and 1, such as 0.95. If `NULL`, none are
#'   returned.
#' @param predlev The level of the prediction limits; see "What the
#'   prediction limits include". If `NULL`, none are returned.
#' @param include_pred_sd If `TRUE`, add the prediction standard deviation
#'   as a column, `pred_sd`: the standard deviation that the prediction
#'   limits are built from.
#'   It combines the uncertainty of the curve with the scatter of a gauging,
#'   so it is not the standard error of the fitted curve. It is in the
#'   units of discharge: for [rc_powerlaw_log()], which takes a new gauging
#'   to be lognormal about the curve, it is the standard deviation of that
#'   lognormal distribution. With `method = "boot"`, the curve's part is
#'   the spread of the refitted curves.
#' @param new_measurement_sd <[`data-masking`][rlang::args_data_masking]>
#'   The standard deviation of the measurement error of a new gauging at
#'   each stage, to add to the prediction limits and to `pred_sd`: in the
#'   units of discharge, as one value for every stage or one for each.
#'   The default, 0, adds none. See "What the prediction limits include".
#' @param method For least-squares fits, how the limits are computed:
#'   [method_delta()] (the default, or `"delta"`), the fit's own analytic
#'   limits, or [method_boot()] (or `"boot"`), a bootstrap, whose settings
#'   go in `method_boot()`, such as the number of resamples. See "Choosing
#'   a method" and "The bootstrap". A Bayesian fit has no `method`.
#' @return A tibble with the stages (`stage`), the predicted discharges
#'   (`fit`) and, if requested, the lower and upper confidence limits
#'   (`ci_lwr`, `ci_upr`), prediction limits (`pi_lwr`, `pi_upr`) and
#'   prediction standard deviation (`pred_sd`). The last column,
#'   `extrapolated`, is `TRUE` for a stage outside the range of the
#'   gaugings, where no gauging supports the curve; treat those rows with
#'   care. Which columns are present
#'   depends only on what was asked for, never on the kind of fit, the
#'   variance scheme or the method, so results from different fits stack.
#'   A quantity that cannot be computed is `NA`.
#' @seealso [method_boot()] for the bootstrap's settings;
#'   [rating_table()] for a table of stage and discharge, and
#'   [plot.rating_curve()] to draw the curve with its limits.
#' @examples
#' fit <- rc_powerlaw(discharge, stage, data = thompson)
#'
#' # the curve alone
#' predict(fit, c(1, 3, 6))
#'
#' # with 95% confidence and prediction limits
#' predict(fit, c(1, 3, 6), conflev = 0.95, predlev = 0.95)
#'
#' # the prediction standard deviation
#' predict(fit, c(1, 3, 6), include_pred_sd = TRUE)
#'
#' # bootstrap limits; B is small here to keep the example quick
#' set.seed(1)
#' predict(
#'   fit,
#'   c(1, 3, 6),
#'   conflev = 0.95,
#'   method = method_boot(B = 50)
#' )
#'
#' # the same call works for every kind of fit
#' fit_log <- rc_powerlaw_log(discharge, stage, data = thompson)
#' predict(fit_log, c(1, 3, 6), conflev = 0.95)
#'
#' fit_poly <- rc_poly(discharge, stage, data = thompson, degree = 3)
#' predict(fit_poly, c(1, 3, 6), conflev = 0.95)
#'
#' fit_loess <- rc_loess(discharge, stage, data = thompson)
#' predict(fit_loess, c(1, 3, 6), conflev = 0.95)
#'
#' # the columns never depend on the fit, so results stack
#' rbind(
#'   predict(fit, 3, conflev = 0.95),
#'   predict(fit_loess, 3, conflev = 0.95)
#' )
#'
#' # Measurement error. The fit is given the standard deviation of each
#' # gauging's; a new gauging at each stage is taken to have one of 2% of
#' # the flow.
#' reported <- thompson[!is.na(thompson$uncertainty_pct), ]
#' fit_known <- rc_powerlaw(
#'   discharge,
#'   stage,
#'   data = reported,
#'   measurement_sd = uncertainty_pct / 100 * discharge / 2
#' )
#' at <- tibble::tibble(stage = c(1, 3, 6))
#' at$flow <- predict(fit_known, stage, new_data = at)$fit
#' predict(fit_known, stage, new_data = at, predlev = 0.95)
#' # with the measurement error of the new gauging
#' predict(
#'   fit_known,
#'   stage,
#'   new_data = at,
#'   predlev = 0.95,
#'   new_measurement_sd = 0.02 * flow
#' )
#'
#' # A two-segment curve: compare the two methods either side of the
#' # breakpoint, at about 1.6 m. The delta band jumps there, and the
#' # bootstrap band does not.
#' if (requireNamespace("RBaM", quietly = TRUE)) {
#'   sauze <- sauze()
#'   fit2 <- rc_powerlaw2(
#'     discharge,
#'     stage,
#'     data = sauze,
#'     breakpoint_start = 1
#'   )
#'   hp <- c(1, 1.5, 2, 4)
#'   predict(fit2, hp, conflev = 0.95)
#'   predict(fit2, hp, conflev = 0.95, method = method_boot(B = 50))
#' }
#' @name predict.rating_curve
#' @aliases predict.rating_curve
#' @rdname predict.rating_curve
#' @export
predict.rc_powerlaw <- function(
  object,
  new_stage = NULL,
  ...,
  new_data = NULL,
  conflev = NULL,
  predlev = NULL,
  include_pred_sd = FALSE,
  new_measurement_sd = 0,
  method = method_delta()
) {
  method <- resolve_method(method)
  checkmate::assert_flag(include_pred_sd)
  rlang::check_dots_empty()
  new_stage <- in_new_data(rlang::enquo(new_stage), new_data)
  new_measurement_sd <- in_new_data(
    rlang::enquo(new_measurement_sd),
    new_data
  )
  predict_rows(
    object,
    new_stage,
    conflev,
    predlev,
    include_pred_sd,
    dry = method$name == "delta",
    new_measurement_sd = new_measurement_sd,
    compute = function(new_stage) {
      if (method$name == "boot") {
        return(boot_limits(
          object,
          new_stage = new_stage,
          conflev = conflev,
          predlev = predlev,
          pred_sd = include_pred_sd,
          settings = method
        ))
      }
      if (has_scatter(object$settings$variance)) {
        return(scatter_limits(
          object,
          new_stage,
          conflev,
          predlev,
          include_pred_sd
        ))
      }
      predlim <- !is.null(predlev)
      conflim <- !is.null(conflev)
      wts_code <- object$settings$variance$type
      stage <- if (is.null(new_stage)) stage_grid(object) else new_stage
      # NA stages are allowed, and come back as NA rows; Inf is an error
      checkmate::assert_numeric(
        stage,
        min.len = 1,
        finite = TRUE,
        any.missing = TRUE
      )
      stage_df <- data.frame(stage = stage)
      mod <- object[["model"]]
      if (inherits(mod, "gnls")) {
        # the power was estimated, by nlme::gnls()
        out_df <- gnls_limits(
          mod,
          stage_df,
          object$curve_parameters,
          object$variance$exponent,
          conflev,
          predlev
        )
        if (include_pred_sd) {
          out_df <- add_pred_sd(out_df, object)
        }
        return(out_df)
      }
      yvec <- unname(stats::predict(mod, newdata = stage_df))
      out_df <- data.frame(stage = stage, fit = yvec)
      if (conflim) {
        if (wts_code == "const" || wts_code == "spec") {
          ci_mat <- investr::predFit(
            mod,
            newdata = stage_df,
            interval = "confidence",
            level = conflev
          )
        } else {
          ci_mat <- nlspw_limits(
            mod,
            type = "confidence",
            level = conflev,
            stage = stage
          )
        }
        ci_mat <- ci_mat[, c("lwr", "upr"), drop = FALSE]
        colnames(ci_mat) <- paste0("ci_", colnames(ci_mat))
        out_df <- cbind(out_df, as.data.frame(ci_mat))
      }
      if (predlim) {
        if (wts_code == "const") {
          pi_mat <- investr::predFit(
            mod,
            newdata = stage_df,
            interval = "prediction",
            level = predlev
          )
        } else {
          pi_mat <- nlspw_limits(
            mod,
            type = "prediction",
            level = predlev,
            stage = stage
          )
        }
        pi_mat <- pi_mat[, c("lwr", "upr"), drop = FALSE]
        colnames(pi_mat) <- paste0("pi_", colnames(pi_mat))
        out_df <- cbind(out_df, as.data.frame(pi_mat))
      }
      out_df <- tibble::as_tibble(out_df)
      if (include_pred_sd) {
        out_df <- add_pred_sd(out_df, object)
      }
      out_df
    }
  )
}


#' Limits for a power law fitted with the power of its scatter estimated
#'
#' Delta-method limits for a power law fitted by [nlme::gnls()] with the
#' scatter proportional to a power of the fitted flow. The curve's standard
#' error is `sqrt(g' V g)`, where `g` is the gradient of `a (h - c)^b` in its
#' estimated parameters (`c` may be fixed) and `V` their covariance matrix. A new gauging adds its scatter,
#' `sigma^2 fit^(2 power)`. The estimated power is treated as known, and the
#' limits use the t distribution on the fit's residual degrees of freedom.
#'
#' @param mod An [nlme::gnls()] fit of `a * (stage - c)^b`.
#' @param stage_df Data frame of stages, with column `stage`.
#' @param pars The curve's parameters, `a`, `b` and `c`.
#' @param power The estimated power of the scatter.
#' @param conflev,predlev Levels, or `NULL` to omit those limits.
#' @return A tibble of predictions and limits.
#' @noRd
gnls_limits <- function(mod, stage_df, pars, power, conflev, predlev) {
  a <- pars[["a"]]
  b <- pars[["b"]]
  c <- pars[["c"]]
  depth <- stage_df$stage - c
  fit <- a * depth^b
  gradient <- cbind(
    a = depth^b,
    b = fit * log(depth),
    c = -a * b * depth^(b - 1)
  )
  estimated <- names(stats::coef(mod))
  gradient <- gradient[, estimated, drop = FALSE]
  vcov_mat <- stats::vcov(mod)[estimated, estimated, drop = FALSE]
  se_fit <- sqrt(rowSums((gradient %*% vcov_mat) * gradient))
  df <- mod$dims$N - mod$dims$p
  out_df <- data.frame(stage = stage_df$stage, fit = fit)
  if (!is.null(conflev)) {
    margin <- stats::qt((1 + conflev) / 2, df) * se_fit
    out_df$ci_lwr <- fit - margin
    out_df$ci_upr <- fit + margin
  }
  if (!is.null(predlev)) {
    se_new <- sqrt(se_fit^2 + mod$sigma^2 * fit^(2 * power))
    margin <- stats::qt((1 + predlev) / 2, df) * se_new
    out_df$pi_lwr <- fit - margin
    out_df$pi_upr <- fit + margin
  }
  tibble::as_tibble(out_df)
}
