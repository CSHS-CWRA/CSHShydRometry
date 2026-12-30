# The structure shared by every fit, and the methods that rely on it.

#' Rating curve fits
#'
#' Every `rc_*()` constructor returns a list with class
#' `c("rc_<method>", "rating_curve")`. These elements are part of the
#' interface:
#'
#' \describe{
#'   \item{`call`}{The call that made the fit, as it was typed.}
#'   \item{`gaugings`}{A tibble of the gaugings used, with columns
#'     `discharge` and `stage`, after dropping any with a missing value,
#'     and `date` if dates were given.}
#'   \item{`curve_parameters`}{The estimated parameters of the curve, as a named list with
#'     one element per parameter type. For a multi-segment curve an element
#'     holds one value per segment (for `k`, per breakpoint); elements may
#'     differ in length where a parameter is fixed by how the segments join. Empty
#'     for [rc_loess()], which has no parameters. [coef()] returns the same
#'     estimates as a flat named vector.}
#'   \item{`settings`}{The arguments the fit was made with, including any
#'     user-supplied variances, aligned with `gaugings`. Enough to refit.}
#'   \item{`variance`}{For constructors with a `variance` argument: the
#'     variance scheme, with what it estimated filled in. Printing the fit
#'     shows the estimates by name.}
#' }
#'
#' Printing a fit shows its estimates. Use [fitted()], [residuals()],
#' [coef()], [vcov()], [nobs()] and [predict()][predict.rating_curve]
#' rather than reaching into the fit for those quantities.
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
#' @examples
#' fit <- rc_powerlaw(discharge, stage, data = thompson)
#' class(fit)
#'
#' # the parts of a fit that are part of the interface
#' fit$gaugings
#' fit$curve_parameters
#' fit$variance
#'
#' # the estimates, from the functions meant for them
#' coef(fit)
#' coef(fit, "variance")
#' @name rating_curve
NULL


#' Print a rating curve fit
#'
#' Shows everything a fit estimated: the call that made it; the curve,
#' with each parameter's estimate and standard error; how the gaugings
#' scatter about it, with the scatter's estimated parameters; and how far
#' the gaugings depart from the curve, in percent. A Bayesian fit adds
#' its priors and whether the sampler settled. There is no `summary()`
#' method: nothing is held back for one.
#'
#' The standard errors say how well each parameter is pinned down, not
#' how well the curve is: a power law's coefficient, exponent and offset
#' can stand in for one another, so each can be uncertain where the curve
#' is not. For the curve's uncertainty, use
#' [predict()][predict.rating_curve]. A Bayesian fit shows the
#' standard deviation of the posterior in their place.
#'
#' The last line is the root mean square of the gaugings' departures from
#' the curve, as percentages of the fitted discharge: of
#' `residuals(fit, type = "percent")`. It reads the same for every kind of
#' fit.
#'
#' Every fit carries `"rating_curve"` as its last class, so this one method
#' covers all of them.
#'
#' @param x A rating curve fit.
#' @param ... Ignored.
#' @return `x`, invisibly. Called for the printed output.
#' @seealso [coef()][coef.rating_curve] and [vcov()][coef.rating_curve]
#'   for the numbers printed.
#' @examples
#' rc_powerlaw(discharge, stage, data = thompson)
#' @export
print.rating_curve <- function(x, ...) {
  call <- deparse(x$call)
  if (is.null(x$call) || sum(nchar(call)) > 500) {
    # not made by a call worth reading, as from do.call()
    call <- paste0(class(x)[1], "()")
  }
  cat("Call:\n", paste(call, collapse = "\n"), "\n\n", sep = "")
  bayes <- inherits(x, "rc_bayes")
  spread <- if (bayes) "Post. SD" else "Std. Error"
  # four significant figures of each number, whatever its size
  show <- function(estimate, sd = NULL) {
    table <- cbind(Estimate = estimate)
    if (!is.null(sd)) {
      table <- cbind(table, sd)
      colnames(table)[2] <- spread
    }
    text <- formatC(table, digits = 4, format = "g", flag = "#")
    text[is.na(table)] <- ""
    dimnames(text) <- dimnames(table)
    print(text, quote = FALSE, right = TRUE)
  }

  cat("Curve: ", curve_label(x), "\n", sep = "")
  estimate <- stats::coef(x)
  if (length(estimate)) {
    show(estimate, sqrt(diag(stats::vcov(x))))
  }

  scatter <- scatter_parameters(x)
  cat("\nScatter: ", scatter_label(x), "\n", sep = "")
  show(scatter, if (bayes) apply(x$draws[names(scatter)], 2, stats::sd))

  if (bayes) {
    cat("\n")
    print(x$priors)
    checks <- x$diagnostics
    cat(
      sprintf(
        paste0(
          "\nSampler: %d draws from %d runs. Highest R-hat %.2f; fewest\n",
          "  independent draws %.0f.\n"
        ),
        nrow(x$draws),
        length(unique(x$draws$chain)),
        max(checks$rhat),
        min(checks$ess)
      )
    )
    if (!isTRUE(all(checks$rhat <= 1.05 & checks$ess >= 100))) {
      cat(
        "It did not settle: do not rely on these numbers. See",
        "`plot_trace()`.\n"
      )
    }
  }
  percent <- stats::residuals(x, type = "percent")
  # no percent where the curve gives no flow
  above <- is.finite(percent)
  cat(
    sprintf(
      "\n%d gaugings depart from the curve by %.1f%% (root mean square).\n",
      sum(above),
      sqrt(mean(percent[above]^2))
    )
  )
  if (!all(above)) {
    cat(
      sprintf(
        "%d more, where the curve gives no flow, %s left out of that.\n",
        sum(!above),
        if (sum(!above) == 1) "is" else "are"
      )
    )
  }
  invisible(x)
}


# The curve a fit estimates, in words and symbols, for printing.
curve_label <- function(x) {
  if (inherits(x, "rc_loess")) {
    return("a loess curve, which has no parameters")
  }
  if (inherits(x, "rc_poly")) {
    degree <- length(x$curve_parameters) - 1
    terms <- c("b0", "b1 stage", sprintf("b%d stage^%d", 2:9, 2:9))
    return(paste("discharge =", paste(terms[0:degree + 1], collapse = " + ")))
  }
  combine <- x$settings$combine
  if (is.null(combine)) {
    return(paste0(
      "discharge = a (stage - c)^b",
      if (inherits(x, "rc_powerlaw_log")) ", fitted on the log scale"
    ))
  }
  paste0(
    "discharge = a1 (stage - c1)^b1 below the breakpoint k, and\n  ",
    switch(
      combine,
      replace = "a2 (stage - c2)^b2",
      add = "a1 (k - c1)^b1 + a2 (stage - k)^b2",
      growing = "a1 (stage - c1)^b1 + a2 (stage - k)^b2"
    ),
    " above it"
  )
}


#' The scatter's estimated parameters
#'
#' By the names the fit prints them under, which are those of the
#' standard deviation they give a gauging: `sd`; `scale * discharge`;
#' `intercept + scale * discharge`; or `scale * discharge^power`. Under
#' `var_spec()` alone, `scale` multiplies the standard deviations given.
#'
#' @param object A fit.
#' @return A named numeric vector.
#' @noRd
scatter_parameters <- function(object) {
  if (inherits(object, "rc_powerlaw_log")) {
    return(c(sdlog = object$rse))
  }
  variance <- object$variance
  g <- variance$scatter_sd
  shape <- if (variance$type == "sum") variance$scatter else variance$type
  switch(
    shape,
    const = c(sd = if (is.null(g)) object$rse else g[["g1"]]),
    prop = c(scale = if (is.null(g)) object$rse else g[["g2"]]),
    linear = c(intercept = g[["g1"]], scale = g[["g2"]]),
    power = c(scale = object$rse, power = variance$exponent),
    spec = c(scale = object$rse)
  )
}


# How a fit's gaugings scatter, in words and symbols, for printing.
scatter_label <- function(object) {
  if (inherits(object, "rc_powerlaw_log")) {
    return("standard deviation of the log of a gauging = sdlog")
  }
  variance <- object$variance
  shape <- if (variance$type == "sum") variance$scatter else variance$type
  form <- switch(
    shape,
    const = "sd",
    prop = "scale * discharge",
    linear = "intercept + scale * discharge",
    power = "scale * discharge^power",
    spec = "scale * that given to var_spec()"
  )
  if (variance$type == "sum") {
    return(paste0(
      "each gauging's variance as given to var_spec(), plus that of\n  ",
      "a standard deviation = ", form
    ))
  }
  paste("standard deviation of a gauging =", form)
}


#' Estimated parameters of a rating curve
#'
#' `coef()` gives the estimated parameters of the curve, the contents of
#' `object$curve_parameters`, as a flat named numeric vector. For a
#' single-segment curve the names are those of `curve_parameters`; for a
#' multi-segment curve they carry the segment number, as in the model
#' formula (`a1`, `b2`, `k`, ...), in the order of the lower segment, the
#' upper segment and the breakpoint. `coef(fit, "variance")` gives the
#' estimated parameters of the scatter instead.
#'
#' `vcov()` gives the variances and covariances of the curve's
#' parameters, whose diagonal holds the squares of the standard errors
#' that printing a fit shows. Some have none, and are `NA`:
#'
#' * a parameter held at a number, such as a given `offset`;
#' * the breakpoint `k` of a least-squares two-segment fit: the curve has
#'   a corner there, and the approximation behind the standard errors
#'   does not hold for it. Use `predict(method = "boot")` for limits near
#'   the breakpoint;
#' * the parameter of a least-squares two-segment fit that is not
#'   estimated but follows from the others: `a2` under
#'   `combine = "replace"`, the value at which the segments meet at the
#'   breakpoint, and `c2` under `"add"` and `"growing"`, which is `k`.
#'
#' For a Bayesian fit they are those of the posterior draws.
#'
#' `nobs()` gives the number of gaugings the curve was fitted to.
#'
#' @param object A rating curve fit.
#' @param component Which parameters to give: those of the `"curve"`, the
#'   default, or those of the `"variance"`, which say how the gaugings
#'   scatter about the curve. They carry the names that printing the fit
#'   shows them under; see "The estimates" in [variance].
#' @param ... Ignored.
#' @return `coef()`: a named numeric vector; empty for [rc_loess()].
#'   `vcov()`: a matrix with a row and a column for each parameter.
#'   `nobs()`: a whole number.
#' @examples
#' fit <- rc_powerlaw(discharge, stage, data = thompson)
#' coef(fit)
#' coef(fit, "variance")
#'
#' # standard errors
#' sqrt(diag(vcov(fit)))
#'
#' nobs(fit)
#' @export
coef.rating_curve <- function(
  object,
  component = c("curve", "variance"),
  ...
) {
  component <- rlang::arg_match(component)
  if (component == "variance") {
    return(scatter_parameters(object))
  }
  pars <- object$curve_parameters
  if (!length(pars)) {
    return(stats::setNames(numeric(0), character(0)))
  }
  pars <- unlist(pars)
  if ("k" %in% names(pars)) {
    # two segments: the lower one's parameters, the upper one's, then the
    # breakpoint, as the least-squares fit has them
    by_segment <- c("a1", "b1", "c1", "a2", "b2", "c2", "k")
    pars <- pars[intersect(by_segment, names(pars))]
  }
  pars
}


#' @rdname coef.rating_curve
#' @export
coef.rc_powerlaw2 <- function(
  object,
  component = c("curve", "variance"),
  ...
) {
  component <- rlang::arg_match(component)
  if (component == "variance") {
    return(scatter_parameters(object))
  }
  pars <- stats::coef(object$model)
  # the model lacks the parameter that follows from the others: a2 under
  # "replace", and c2, which is k, under "add" and "growing"
  pars[["a2"]] <- object$curve_parameters$a[2]
  pars[["c2"]] <- object$curve_parameters$c[2]
  # and c1 where `offset` was given
  pars[["c1"]] <- object$curve_parameters$c[1]
  pars[intersect(c("a1", "b1", "c1", "a2", "b2", "c2", "k"), names(pars))]
}


#' @rdname coef.rating_curve
#' @export
vcov.rating_curve <- function(object, ...) {
  estimate <- stats::coef(object)
  names <- names(estimate)
  out <- matrix(
    NA_real_,
    length(names),
    length(names),
    dimnames = list(names, names)
  )
  if (inherits(object, "rc_bayes")) {
    sampled <- intersect(names, c(object$diagnostics$parameter, "c2"))
    out[sampled, sampled] <- stats::cov(as.matrix(object$draws[sampled]))
    return(out)
  }
  model <- object$model
  v <- if (!inherits(model, "loess")) {
    tryCatch(stats::vcov(model), error = function(e) NULL)
  }
  if (is.null(v)) {
    return(out)
  }
  if (!is.null(object$model_scale)) {
    # scatter estimated beside known variances: the model behind the fit
    # estimated a scale all the same, which is undone here
    v <- v / object$model_scale^2
  }
  if (inherits(object, "rc_powerlaw_log")) {
    # the model has log(a), then b and c: by the delta method, the
    # standard error of a is a times that of its log
    by <- c(estimate[["a"]], 1, 1)[seq_len(nrow(v))]
    v <- v * outer(by, by)
    dimnames(v) <- rep(list(c("a", "b", "c")[seq_len(nrow(v))]), 2)
  } else if (inherits(object, "rc_poly") && nrow(v) == length(names)) {
    dimnames(v) <- list(names, names)
  }
  have <- intersect(names, rownames(v))
  out[have, have] <- v[have, have]
  if (inherits(object, "rc_powerlaw2")) {
    out["k", ] <- out[, "k"] <- NA_real_
  }
  out
}


#' @rdname coef.rating_curve
#' @importFrom stats nobs
#' @export
nobs.rating_curve <- function(object, ...) {
  nrow(object$gaugings)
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
#'   per new gauging. A scaled or percent residual is `NaN` where there is
#'   nothing to scale by: at a gauging of no flow that the curve fits
#'   exactly.
#' @examples
#' fit <- rc_powerlaw(discharge, stage, data = thompson)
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
    on_log <- c("fit", "ci_lwr", "ci_upr", "pi_lwr", "pi_upr")
    limits[on_log] <- lapply(limits[on_log], log)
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
