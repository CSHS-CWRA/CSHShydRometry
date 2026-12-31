# predict() for the least-squares fits, and what it shares with the
# Bayesian fits: the rows a prediction returns. The limits come from
# delta_limits(), below, or from boot_limits(), in boot.R.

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
#' @order 1
#' @export
predict.rating_curve <- function(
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
  boot <- method$name == "boot"
  predict_rows(
    object,
    new_stage,
    conflev,
    predlev,
    include_pred_sd,
    # each resample of the bootstrap has an offset of its own
    dry = !boot,
    new_measurement_sd = new_measurement_sd,
    compute = function(stage) {
      if (boot) {
        return(boot_limits(
          object,
          stage,
          conflev,
          predlev,
          include_pred_sd,
          settings = method
        ))
      }
      delta_limits(object, stage, conflev, predlev, include_pred_sd)
    }
  )
}


#' The rows of a prediction: one for every stage asked for
#'
#' What `predict()` does the same way for every kind of fit. A missing
#' stage comes back as a row of `NA`. A stage at or below a power law's
#' offset has no flow: the curve is flat at zero there, so its confidence
#' limits are zero too, and a gauging scatters about zero as the variance
#' scheme says. Every row is marked as within the gauged stages or not.
#' The measurement uncertainty of a new gauging is added last, to whatever
#' the fit gave.
#'
#' @param object The fit.
#' @param new_stage The stages asked for, or `NULL` for the fit's own grid.
#' @param conflev,predlev As given to `predict()`.
#' @param pred_sd Whether to add the `pred_sd` column: `include_pred_sd`
#'   of `predict()`.
#' @param dry Whether stages at or below the offset are filled in here.
#'   `FALSE` where `compute` deals with them itself: the bootstrap and the
#'   Bayesian fits, whose resamples and draws each have their own offset.
#' @param compute A function of the stages that are left, returning their
#'   rows.
#' @param new_measurement_sd As given to `predict()`: one standard
#'   deviation, or one for each stage.
#' @return A tibble: `stage`, `fit`, the columns asked for, and
#'   `extrapolated`.
#' @noRd
predict_rows <- function(
  object,
  new_stage,
  conflev,
  predlev,
  pred_sd,
  dry,
  compute,
  new_measurement_sd = 0
) {
  check_level(conflev, "conflev")
  check_level(predlev, "predlev")
  checkmate::assert_numeric(
    new_measurement_sd,
    lower = 0,
    finite = TRUE,
    min.len = 1L
  )
  if (!length(new_measurement_sd) %in% c(1L, length(new_stage))) {
    stop(
      "`new_measurement_sd` must be one standard deviation, or one for ",
      "each stage in `new_stage`.",
      call. = FALSE
    )
  }
  gauged <- range(object$gaugings$stage)
  rows <- function(stage, m) {
    add_measurement(compute(stage), object, m, predlev, pred_sd)
  }
  finish <- function(out) {
    out$extrapolated <- out$stage < gauged[1] | out$stage > gauged[2]
    out
  }
  if (is.null(new_stage)) {
    return(finish(rows(NULL, new_measurement_sd)))
  }
  # NA stages are allowed; Inf is an error
  checkmate::assert_numeric(
    new_stage,
    min.len = 1,
    finite = TRUE,
    any.missing = TRUE
  )
  m <- rep_len(new_measurement_sd, length(new_stage))
  dry <- dry & !is.na(new_stage) & new_stage <= offset_of(object)
  ask <- !is.na(new_stage) & !dry
  if (all(ask)) {
    return(finish(rows(new_stage, m)))
  }
  columns <- c(
    "fit",
    if (!is.null(conflev)) c("ci_lwr", "ci_upr"),
    if (!is.null(predlev)) c("pi_lwr", "pi_upr"),
    if (pred_sd) "pred_sd"
  )
  out <- tibble::tibble(stage = new_stage)
  out[columns] <- NA_real_
  if (any(ask)) {
    computed <- rows(new_stage[ask], m[ask])
    out[ask, columns] <- computed[columns]
    # the bootstrap reports how many resamples fitted
    attr(out, "B_success") <- attr(computed, "B_success")
  }
  if (any(dry)) {
    out[dry, columns] <- 0
    # a fit on the log scale scatters in proportion to the flow; either
    # way, the gauging's own measurement error is added
    sd0 <- if (inherits(object, "rc_powerlaw_log")) {
      0
    } else {
      scatter_sd(object, 0)
    }
    sd0 <- sqrt(sd0^2 + m[dry]^2)
    if (!is.null(predlev)) {
      half <- stats::qt(1 - (1 - predlev) / 2, residual_df(object)) * sd0
      out$pi_lwr[dry] <- -half
      out$pi_upr[dry] <- half
    }
    if (pred_sd) {
      out$pred_sd[dry] <- sd0
    }
  }
  finish(out)
}


#' Add a new gauging's measurement uncertainty to a prediction
#'
#' The prediction limits and `pred_sd` a fit gives are for the scatter its
#' variance scheme describes. A gauging measured with standard deviation
#' `m` scatters by that much more, independently, so the variances add.
#'
#' For a least-squares fit the limits are the curve plus or minus a t
#' quantile times a standard deviation, on the scale the model is fitted
#' on, so that standard deviation is read back from them and widened. For
#' a Bayesian fit they are quantiles of the posterior predictive
#' distribution, found again with each draw's scatter widened.
#'
#' @param out Rows from a fit's `predict()` method.
#' @param object The fit.
#' @param m The standard deviations to add: one, or one for each row.
#' @param predlev,pred_sd As in `predict_rows()`.
#' @return `out`, with `pi_lwr`, `pi_upr` and `pred_sd` widened.
#' @noRd
add_measurement <- function(out, object, m, predlev, pred_sd) {
  if (!anyNA(m) && all(m == 0)) {
    return(out)
  }
  m <- rep_len(m, nrow(out))
  if (pred_sd) {
    out$pred_sd <- sqrt(out$pred_sd^2 + m^2)
  }
  if (is.null(predlev)) {
    return(out)
  }
  if (inherits(object, "rc_bayes")) {
    limits <- bayes_prediction_limits(object, out$stage, predlev, m)
    out$pi_lwr <- limits$lwr
    out$pi_upr <- limits$upr
    return(out)
  }
  quantile <- stats::qt((1 + predlev) / 2, df = residual_df(object))
  half <- quantile * sqrt(((out$pi_upr - out$fit) / quantile)^2 + m^2)
  lwr <- out$fit - half
  upr <- out$fit + half
  if (inherits(object, "rc_powerlaw_log")) {
    # ponytail: a lognormal gauging plus a normal measurement error has no
    # simple quantile. Where there is flow, the error is taken to the log
    # scale to first order, as `m / fit`; good while it is a small part
    # of the flow.
    flow <- !is.na(out$fit) & out$fit > 0
    sd_log <- sqrt(
      (log(out$pi_upr / out$fit) / quantile)^2 + (m / out$fit)^2
    )
    lwr[flow] <- (out$fit * exp(-quantile * sd_log))[flow]
    upr[flow] <- (out$fit * exp(quantile * sd_log))[flow]
  }
  out$pi_lwr <- lwr
  out$pi_upr <- upr
  out
}


# A level for limits: one number between 0 and 1, or NULL for no limits.
check_level <- function(level, name) {
  if (is.null(level) || checkmate::test_number(level, lower = 0, upper = 1)) {
    return(invisible())
  }
  percent <- checkmate::test_number(level, lower = 1, upper = 100)
  stop(
    "`", name, "` must be one number between 0 and 1, such as 0.95 for ",
    "95% limits",
    if (percent) paste0(": for ", level, "% limits, give ", level / 100),
    ".",
    call. = FALSE
  )
}


#' Limits by the delta method
#'
#' The `method = "delta"` limits of every least-squares fit. On the scale
#' the model is fitted on, a limit is the curve plus or minus a t quantile
#' times a standard deviation: for confidence limits, the standard error
#' of the curve; for prediction limits, that and the scatter of a gauging
#' about the curve, added as variances. The t distribution is on the
#' fit's residual degrees of freedom. A fit on the log scale has its
#' curve and limits there, and they are taken back to discharge.
#'
#' @param object A least-squares fit.
#' @param new_stage The stages, or `NULL` for the fit's own grid.
#' @param conflev,predlev Levels, or `NULL` to leave those limits out.
#' @param pred_sd Whether to add the prediction standard deviation, in the
#'   units of discharge.
#' @return A tibble: `stage`, `fit`, and the columns asked for.
#' @noRd
delta_limits <- function(
  object,
  new_stage = NULL,
  conflev = NULL,
  predlev = NULL,
  pred_sd = FALSE
) {
  stage <- if (is.null(new_stage)) stage_grid(object) else new_stage
  curve <- curve_se(object, stage)
  sd_new <- sqrt(curve$se^2 + scatter_sd(object, curve$fit)^2)
  to_discharge <- if (inherits(object, "rc_powerlaw_log")) exp else identity
  limit <- function(level, sd, side) {
    quantile <- stats::qt((1 + level) / 2, df = residual_df(object))
    to_discharge(curve$fit + side * quantile * sd)
  }
  out <- tibble::tibble(stage = stage, fit = to_discharge(curve$fit))
  if (!is.null(conflev)) {
    out$ci_lwr <- limit(conflev, curve$se, -1)
    out$ci_upr <- limit(conflev, curve$se, 1)
  }
  if (!is.null(predlev)) {
    out$pi_lwr <- limit(predlev, sd_new, -1)
    out$pi_upr <- limit(predlev, sd_new, 1)
  }
  if (pred_sd) {
    out$pred_sd <- sd_of_discharge(object, out$fit, sd_new)
  }
  out
}


#' The curve and its standard error, by the delta method
#'
#' Both on the scale the model is fitted on. The standard error is the
#' one the model behind the fit gives its fitted values: that of the
#' curve taken as a straight line in its parameters about their
#' estimates, which a polynomial is and a power law is not.
#'
#' @param object A least-squares fit.
#' @param stage The stages.
#' @return A list: `fit`, the curve at each stage, and `se`, its standard
#'   error.
#' @noRd
curve_se <- function(object, stage) {
  model <- object$model
  at <- data.frame(stage = stage)
  curve <- if (inherits(model, "loess")) {
    # `se.fit` is the standard error of the fitted curve, not of a new
    # gauging (?predict.loess calls it `se`, but the element is named
    # se.fit). Loess is a linear smoother, and se.fit is the residual
    # scale times the root sum of squares of the smoother weights, each
    # divided by its gauging's weight; it leaves out any smoothing bias.
    stats::predict(model, newdata = at, se = TRUE)
  } else if (inherits(model, "gnls")) {
    gnls_curve_se(model, stage, object$curve_parameters)
  } else {
    # nls() and lm()
    investr::predFit(model, newdata = at, se.fit = TRUE)
  }
  se <- unname(curve$se.fit)
  if (!is.null(object$model_scale)) {
    # scatter estimated beside known variances: the model behind the fit
    # estimated a scale all the same, which is undone here
    se <- se / object$model_scale
  }
  list(fit = unname(curve$fit), se = se)
}


#' The curve and its standard error, for a power law fitted by gnls()
#'
#' [nlme::gnls()] gives its fitted values no standard error, so it is
#' worked out here: `sqrt(g' V g)`, where `g` is the gradient of
#' `a (h - c)^b` in the parameters that were estimated (`c` may have been
#' given) and `V` is their covariance matrix.
#'
#' @param model An [nlme::gnls()] fit of `a * (stage - c)^b`.
#' @param stage The stages.
#' @param pars The curve's parameters, `a`, `b` and `c`.
#' @return A list: `fit` and `se.fit`.
#' @noRd
gnls_curve_se <- function(model, stage, pars) {
  a <- pars[["a"]]
  b <- pars[["b"]]
  depth <- stage - pars[["c"]]
  fit <- a * depth^b
  gradient <- cbind(
    a = depth^b,
    b = fit * log(depth),
    c = -a * b * depth^(b - 1)
  )
  estimated <- names(stats::coef(model))
  gradient <- gradient[, estimated, drop = FALSE]
  covariance <- stats::vcov(model)[estimated, estimated, drop = FALSE]
  list(fit = fit, se.fit = sqrt(rowSums((gradient %*% covariance) * gradient)))
}


#' The scatter of a gauging about the curve
#'
#' The standard deviation of a new gauging about the curve, where the
#' curve is `fit`, on the scale the model is fitted on: from the fit's
#' variance scheme and what it estimated. `NA` under variances that were
#' given, which say nothing of a new gauging.
#'
#' @param object A least-squares fit.
#' @param fit The curve, in the units of discharge.
#' @return A standard deviation for each value of `fit`.
#' @noRd
scatter_sd <- function(object, fit) {
  if (inherits(object, "rc_powerlaw_log")) {
    return(rep(object$rse, length(fit)))
  }
  if (has_scatter(object$settings$variance)) {
    return(scatter_at(object$variance$scatter_sd, fit))
  }
  power <- switch(
    object$settings$variance$type,
    const = 0,
    prop = 1,
    power = object$variance$exponent,
    NA_real_
  )
  object$rse * abs(fit)^power
}


#' Default stage grid for prediction
#'
#' The grid used when `stage` is not supplied: 1000 points spanning the
#' observed stage range. Factored out so that every function taking `stage`
#' treats a missing one the same way -- extrapolating beyond the gaugings is a
#' decision for the caller to make deliberately, not a default.
#'
#' @param object A fitted rating curve carrying `gaugings`.
#' @param n Number of grid points.
#' @return Numeric vector of stage values.
#' @noRd
stage_grid <- function(object, n = 1000) {
  stage <- object[["gaugings"]][["stage"]]
  checkmate::assert_numeric(stage, min.len = 1L, any.missing = FALSE)
  seq(min(stage), max(stage), length.out = n)
}
