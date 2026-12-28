# The structure shared by every fit, and the methods that rely on it.

#' Rating curve fits
#'
#' Every `rc_*()` constructor returns a list with class
#' `c("rc_<method>", "rating_curve")`. These elements are part of the
#' interface:
#'
#' \describe{
#'   \item{`gaugings`}{A tibble of the gaugings used, with columns
#'     `discharge` and `stage`, after dropping any with a missing value.}
#'   \item{`curve_parameters`}{The estimated parameters of the curve, as a named list with
#'     one element per parameter type. For a multi-segment curve an element
#'     holds one value per segment (for `k`, per breakpoint); elements may
#'     differ in length where a parameter is fixed by how the segments join. Empty
#'     for [rc_loess()], which has no parameters. [coef()] returns the same
#'     estimates as a flat named vector.}
#'   \item{`settings`}{The arguments the fit was made with, including any
#'     user-supplied variances, aligned with `gaugings`. Enough to refit.}
#'   \item{`variance`}{For constructors with a `variance` argument: the
#'     variance scheme, with any estimated parameter filled in, such as the
#'     power estimated under [var_power()] (`fit$variance$exponent`), or
#'     the scatter estimated under [var_linear()], in a sum of schemes, or
#'     by a Bayesian fit (`fit$variance$scatter_sd`).}
#' }
#'
#' Use [fitted()], [residuals()], [coef()] and
#' [predict()][predict.rating_curve] rather than reaching into the fit for
#' those quantities.
#'
#' @section Internal elements:
#' Fits also carry the elements below. They are internal: what they hold
#' depends on the function that made the fit and on the software it uses
#' underneath, and they may change in a later version without notice, in
#' particular as the ways of modelling the scatter develop. Look at them
#' freely, but do not write code that relies on them.
#'
#' \describe{
#'   \item{`model`}{The underlying model object. Its class differs from fit
#'     to fit: [stats::nls()] for most power laws, [stats::lm()] for
#'     [rc_poly()] and for [rc_powerlaw_log()] with `offset` given,
#'     [nlme::gnls()] under [var_power()], and [stats::loess()] for
#'     [rc_loess()]. A Bayesian fit has none: it has `draws` instead, which
#'     is part of the interface.}
#'   \item{`rse`}{The residual standard error: the estimated scatter of the
#'     gaugings about the curve, on the scale the variance scheme sets. It
#'     is in the units of discharge under [var_const()], a fraction of the
#'     discharge under [var_prop()], and on the log scale for
#'     [rc_powerlaw_log()]. Under [var_spec()] it is a scale factor for the
#'     variances given, 1 when the gaugings scatter exactly as they say.
#'     Where the scatter is estimated beside variances that are known
#'     ([var_linear()], sums of schemes, and Bayesian fits) there is no
#'     scale left to estimate, and it is 1.}
#'   \item{`weights_used`}{For constructors with a `variance` argument, the
#'     weights the final model was fitted with.}
#'   \item{`irls`}{For constructors with a `variance` argument: `NULL`, or
#'     under [var_prop()], which refits in rounds (iteratively reweighted
#'     least squares), a list giving the number of rounds (`iterations`)
#'     and whether they `converged`.}
#' }
#'
#' Some constructors carry further elements, documented on their own help
#' pages.
#'
#' @name rating_curve
NULL


#' Print a rating curve fit
#'
#' Every fit carries `"rating_curve"` as its second class, so this one method
#' covers all of them.
#'
#' @param x A rating curve fit.
#' @param ... Ignored.
#' @return `x`, invisibly. Called for the printed output.
#' @export
print.rating_curve <- function(x, ...) {
  cl <- class(x)
  cl <- cl[cl != "rating_curve"]
  cl <- paste(cl, collapse = ", ")
  cat("Rating curve model.\n- Method:", cl, "\n")
  invisible(x)
}


#' Estimated parameters of a rating curve
#'
#' The contents of `object$curve_parameters` as a flat named numeric vector. For a
#' single-segment curve the names are those of `curve_parameters`; for a multi-segment
#' curve they carry the segment number, as in the model formula (`a1`, `b2`,
#' `k`, ...).
#'
#' @param object A rating curve fit.
#' @param ... Ignored.
#' @return A named numeric vector; empty for [rc_loess()].
#' @examples
#' coef(rc_powerlaw(discharge, stage, data = thompson))
#' @export
coef.rating_curve <- function(object, ...) {
  pars <- object$curve_parameters
  if (!length(pars)) {
    return(stats::setNames(numeric(0), character(0)))
  }
  unlist(pars)
}


#' @rdname coef.rating_curve
#' @export
coef.rc_powerlaw2 <- function(object, ...) {
  stats::coef(object$model)
}


#' Fitted values and residuals of a rating curve
#'
#' The fitted discharge at each gauging, and the residuals: the gaugings'
#' departures from the curve.
#'
#' Residuals are calculated on the scale the model is fitted on, apart from
#' the `"percent"` type: the log scale for [rc_powerlaw_log()], and
#' discharge, in cubic meters per second, for every other fit. Nothing is
#' transformed back. The `type` of residual is one of:
#'
#' * `"difference"`: observed minus fitted, so `log(observed) - log(fitted)`
#'   for [rc_powerlaw_log()].
#' * `"scaled"`: the difference divided by the standard deviation the fit's
#'   variance scheme gives at that stage (also known as Pearson
#'   residuals). Use these to check the variance scheme: if it is right,
#'   they spread about equally at every stage. [qqnorm()] plots them
#'   against a normal distribution.
#' * `"percent"`: the gauging's departure from the curve as a percentage of
#'   the fitted discharge, `100 * (observed - fitted) / fitted`. Unlike the
#'   other types, it is calculated on discharge whatever scale the model is
#'   fitted on, so it reads the same for every fit.
#' * `"percentile"`: where the gauging falls in the distribution the fit
#'   gives for a gauging at that stage, from 0 to 1: 0.5 is on the curve,
#'   and 0.975 is on the upper 95% prediction limit. It is the scaled
#'   residual's position in a t distribution on the fit's residual degrees
#'   of freedom.
#'
#' @section New gaugings:
#' With `new_stage` and `new_discharge`, the residuals are of gaugings the
#' curve was not fitted to, about the fitted curve. Use them to check new
#' gaugings against a curve: one that the curve describes has a percentile
#' well inside 0 and 1.
#'
#' A new gauging differs from the fitted curve through its own scatter and
#' through the uncertainty of the curve, which are independent, so that
#' prediction variance = (standard error of the curve)^2 + (scatter of a
#' gauging)^2. The `"scaled"` and `"percentile"` residuals of new gaugings
#' use the prediction standard deviation, the one behind the prediction
#' limits of [predict()], where those of the fitted gaugings use the
#' scatter alone. The two are close among the gaugings, and differ beyond
#' them, where the curve is less certain. They are `NA` for a fit with no
#' prediction limits: [rc_loess()], and fits with [var_spec()].
#'
#' One new gauging says little: one in twenty lies outside 95% limits by
#' chance. A pattern says more. Several on one side of the curve at every
#' stage suggest the rating has shifted; departures that begin at some
#' stage and grow above it suggest a change of control.
#'
#' @param object A rating curve fit.
#' @param ... Must be empty.
#' @param type The type of residual: `"difference"` (the default),
#'   `"scaled"`, `"percent"` or `"percentile"`.
#' @param new_stage,new_discharge The stage and discharge of gaugings the
#'   curve was not fitted to, to get their residuals instead; see "New
#'   gaugings".
#' @return A numeric vector, one value per gauging in `object$gaugings`, or
#'   per new gauging.
#' @examples
#' fit <- rc_powerlaw(discharge, stage, data = thompson, variance = "prop")
#' head(fitted(fit))
#' head(residuals(fit))
#'
#' # the residuals in standard deviations, to check the variance scheme
#' head(residuals(fit, type = "scaled"))
#'
#' # each gauging's departure from the curve, in percent
#' head(residuals(fit, type = "percent"))
#'
#' # Checking later gaugings against a curve fitted to earlier ones
#' early <- subset(thompson, date < as.Date("2015-01-01"))
#' late <- subset(thompson, date >= as.Date("2015-01-01"))
#' fit_early <- rc_powerlaw(
#'   discharge,
#'   stage,
#'   data = early,
#'   variance = "prop"
#' )
#' residuals(
#'   fit_early,
#'   type = "percentile",
#'   new_stage = late$stage,
#'   new_discharge = late$discharge
#' )
#' @export
fitted.rating_curve <- function(object, ...) {
  rlang::check_dots_empty()
  stats::predict(object, new_stage = object$gaugings$stage)$fit
}


#' @rdname fitted.rating_curve
#' @export
residuals.rating_curve <- function(
  object,
  ...,
  type = c("difference", "scaled", "percent", "percentile"),
  new_stage = NULL,
  new_discharge = NULL
) {
  rlang::check_dots_empty()
  type <- rlang::arg_match(type)
  if (is.null(new_stage) && is.null(new_discharge)) {
    return(residual_of(
      object,
      discharge = object$gaugings$discharge,
      fit = stats::fitted(object),
      type = type
    ))
  }
  if (is.null(new_stage) || is.null(new_discharge)) {
    stop(
      "`new_stage` and `new_discharge` must be given together.",
      call. = FALSE
    )
  }
  checkmate::assert_numeric(new_stage, min.len = 1, finite = TRUE)
  checkmate::assert_numeric(new_discharge, len = length(new_stage))
  needs_sd <- type %in% c("scaled", "percentile")
  residual_of(
    object,
    discharge = new_discharge,
    fit = stats::predict(object, new_stage = new_stage)$fit,
    type = type,
    sd = if (needs_sd) spread_at(object, new_stage)$prediction
  )
}


# The residual of `discharge` about `fit`, the curve at the same stages.
# Also turns confidence and prediction limits into limits for the
# residuals. `sd` is the standard deviation at each stage, for scaled
# residuals and percentiles; the default is for the gaugings, in their
# order.
residual_of <- function(
  object,
  discharge,
  fit,
  type,
  sd = residual_sd(object)
) {
  if (type == "percent") {
    return(100 * (discharge - fit) / fit)
  }
  logged <- inherits(object, "rc_powerlaw_log")
  residual <- if (logged) log(discharge) - log(fit) else discharge - fit
  if (type == "difference") {
    return(residual)
  }
  scaled <- residual / sd
  if (type == "percentile") {
    return(stats::pt(scaled, df = residual_df(object)))
  }
  scaled
}


# The degrees of freedom the fit's limits use.
residual_df <- function(object) {
  if (inherits(object, "rc_bayes")) {
    # limits come from the posterior draws, not from a t distribution
    return(Inf)
  }
  model <- object$model
  if (inherits(model, "gnls")) {
    return(model$dims$N - model$dims$p)
  }
  if (inherits(model, "loess")) {
    return(model$n - model$enp)
  }
  stats::df.residual(model)
}


# Adds the prediction standard deviation to what predict() returned, for
# `pred_sd = TRUE`, in the units of discharge. NA for a fit with no
# prediction limits.
add_pred_sd <- function(out, object) {
  spread <- suppressMessages(spread_at(object, out$stage))
  out$pred_sd <- sd_of_discharge(object, out$fit, spread$prediction)
  out
}


# A standard deviation on the scale the model is fitted on, `sd`, in the
# units of discharge, where the curve is `fit`.
sd_of_discharge <- function(object, fit, sd) {
  if (!inherits(object, "rc_powerlaw_log")) {
    return(sd)
  }
  # A fit on the log scale takes a new gauging to be lognormal about the
  # curve, with `fit` its geometric mean; this is the lognormal's standard
  # deviation, from that of its log.
  # ponytail: treats the log as normal, where the limits use a t
  # distribution, whose exponential has no finite standard deviation.
  fit * exp(sd^2 / 2) * sqrt(expm1(sd^2))
}


# The standard deviations behind a fit's limits at each stage, on the scale
# the model is fitted on: `curve`, of the fitted curve; `scatter`, of a
# gauging about the curve; and `prediction`, of a new gauging about the
# fitted curve, where prediction^2 = curve^2 + scatter^2. Read back from
# the limits predict() gives, which are the fit plus or minus a t quantile
# times a standard deviation, so they hold beyond the gaugings too.
spread_at <- function(object, stage) {
  level <- 0.95
  limits <- stats::predict(
    object,
    new_stage = stage,
    conflev = level,
    predlev = level
  )
  if (inherits(object, "rc_powerlaw_log")) {
    limits[-1] <- lapply(limits[-1], log)
  }
  quantile <- stats::qt((1 + level) / 2, df = residual_df(object))
  curve <- (limits$ci_upr - limits$fit) / quantile
  prediction <- (limits$pi_upr - limits$fit) / quantile
  scatter <- sqrt(pmax(prediction^2 - curve^2, 0))
  if (all(is.na(prediction))) {
    # No prediction limits, so the fit says nothing of a new gauging's
    # scatter. For drawing, take the fitted gaugings' as a guide.
    # ponytail: specified variances belong to gaugings, not stages;
    # interpolating them on the fitted discharge is a guide between them.
    scatter <- stats::approx(
      stats::fitted(object),
      residual_sd(object),
      xout = if (inherits(object, "rc_powerlaw_log")) {
        exp(limits$fit)
      } else {
        limits$fit
      },
      rule = 2,
      ties = mean
    )$y
  }
  list(curve = curve, scatter = scatter, prediction = prediction)
}


# The standard deviation the fit's variance scheme gives each gauging, on
# the scale the model is fitted on.
residual_sd <- function(object) {
  if (inherits(object, "rc_powerlaw_log")) {
    # fitted on the log scale, with the same standard deviation throughout
    return(rep(object$rse, nrow(object$gaugings)))
  }
  # the weights are the reciprocals of the variances, up to the scale rse^2
  object$rse / sqrt(object$weights_used)
}
