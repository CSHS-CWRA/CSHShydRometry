# Variance schemes: the models of scatter a fit can assume.

#' Variance schemes for rating-curve fits
#'
#' How the scatter of the gaugings about the curve is modelled. Pass one of
#' these as the `variance` argument of [rc_powerlaw()], [rc_poly()],
#' [rc_loess()] or [rc_powerlaw2()], or of the Bayesian fits (see
#' [rc_powerlaw_bayes()] for which they take). The least-squares fits
#' weight each gauging by the reciprocal of its variance.
#'
#' `r lifecycle::badge("experimental")` The interface for modelling the
#' scatter is likely to grow, and may change.
#'
#' * `var_prop()`, the default of every fit: the standard deviation is
#'   proportional to the flow, that is, a constant coefficient of
#'   variation. This is how gaugings usually scatter: the uncertainty of a
#'   measured discharge is close to a percentage of it, so a low flow is
#'   known far more closely, in cubic metres per second, than a flood.
#'   The variances, proportional to
#'   `fitted^2`, depend on the fit itself, so the fit is repeated in rounds:
#'   fit, recompute the weights from the fitted values, refit, each round
#'   starting from the previous round's estimates. The rounds stop once no
#'   fitted discharge changes by more than a fraction `tol` from one round to
#'   the next, or after `maxiter` rounds, with a warning.
#' * `var_const()`: the variance is the same at every flow (ordinary least
#'   squares). The largest flows then decide the curve, and the lowest
#'   stages can be fitted badly, with limits there as wide as at a flood.
#' * `var_power()`: the standard deviation is proportional to a power of the
#'   flow, with the power estimated along with the curve. This adds a
#'   parameter, so the fit is made by generalised least squares with
#'   [nlme::gnls()], starting from the fit under `var_prop()`. It is available
#'   in [rc_powerlaw()] only: that is a matter of implementation, as the other
#'   fitting functions are not made with [nlme::gnls()]. The estimate can be
#'   unstable with few gaugings; compare it with the fit under `var_prop()`.
#'   The limits from `predict()` treat the estimated power as known, so
#'   they leave out the uncertainty in it.
#' * `var_linear()`: the standard deviation is a constant plus a part
#'   proportional to the flow, `intercept + scale * flow`, with both
#'   estimated. This is the "remnant error" of BaRatin. With few gaugings the two parts are
#'   hard to tell apart, and one of them is often estimated as zero.
#'
#' The strings `"const"`, `"prop"`, `"power"` and `"linear"` are shorthand
#' for `var_const()`, `var_prop()`, `var_power()` and `var_linear()` with
#' their defaults.
#'
#' @section The estimates:
#' Printing a fit shows what the scheme estimated, named for the standard
#' deviation it gives a gauging: `sd` under `var_const()`;
#' `scale * flow` under `var_prop()`; `intercept + scale * flow` under
#' `var_linear()`; and `scale * flow^power` under `var_power()`.
#'
#' @section Measurement uncertainty:
#' The measurement error of a gauging is the difference between the
#' discharge it measured and the river's discharge at the time.
#' `measurement_sd` is its standard deviation, for each gauging, in the
#' units of discharge. It is an argument of the fit, beside `variance`,
#' and can name a column of `data`:
#'
#' ```
#' rc_powerlaw(
#'   discharge,
#'   stage,
#'   data = gaugings,
#'   measurement_sd = uncertainty_sd
#' )
#' ```
#'
#' The variance of each gauging is `measurement_sd^2` plus that of the
#' variance scheme. The `measurement_sd` is taken as given, and the scheme
#' estimates the scatter beyond it, such as the rating shifting a little
#' from one gauging to the next; where the gaugings scatter no more than
#' their `measurement_sd`, that is estimated as zero. With
#' `measurement_sd` at 0, its default, the scheme describes all of the
#' scatter.
#'
#' The prediction limits of [predict()][predict.rating_curve] add the
#' scheme's scatter to the uncertainty of the curve. Its
#' `new_measurement_sd` adds the measurement error of a new gauging too.
#'
#' `var_power()` with `measurement_sd` is an error, for now. The power is
#' estimated by [nlme::gnls()], the engine behind `var_power()`, which
#' cannot add known variances to the ones it estimates. That is a limit
#' of the engine and not of the model, and it will go if the engine does.
#'
#' @section How estimated scatter is fitted by least squares:
#' Under `var_linear()`, and wherever `measurement_sd` is given, the
#' weights depend on parameters of the
#' scatter that are not known, so one weighted fit cannot do. The fit goes
#' in rounds: fit the curve with the current variances; estimate the
#' scatter from the residuals, by maximum likelihood taking the curve as
#' known; recompute the variances; and repeat until the fitted discharges
#' settle (pseudo-likelihood; Carroll and Ruppert, 1988). The squared
#' residuals are scaled by `n / (n - p)`, for `n` gaugings and `p` curve
#' parameters, so that constant scatter with nothing known is estimated by
#' the usual residual standard error. Limits from `predict()` treat the
#' estimates as known. A fit takes several times as long as one with
#' known weights, and the bootstrap of a two-segment curve correspondingly
#' longer.
#'
#' @references Carroll, R. J. and Ruppert, D. (1988). *Transformation and
#'   weighting in regression*. Chapman and Hall.
#'
#' @param tol Convergence tolerance: the rounds of fitting stop once no
#'   fitted discharge changes by more than this fraction from one round to
#'   the next.
#' @param maxiter The most rounds to make. A fit that has not settled by
#'   then gives a warning. Where `measurement_sd` is given, the rounds are
#'   those of estimating the scatter beside it.
#' @return An object of class `"rc_variance"`.
#' @examples
#' # proportional, the default
#' rc_powerlaw(discharge, stage, data = thompson)
#'
#' # the same variance at every flow
#' rc_powerlaw(discharge, stage, data = thompson, variance = var_const())
#'
#' # the same, by its shorthand
#' rc_powerlaw(discharge, stage, data = thompson, variance = "const")
#'
#' # the power of the flow estimated too
#' rc_powerlaw(discharge, stage, data = thompson, variance = var_power())
#'
#' # the gaugings' reported uncertainties, as standard deviations, and
#' # scatter beyond them that is proportional to the flow
#' d <- thompson[!is.na(thompson$uncertainty_pct), ]
#' fit <- rc_powerlaw(
#'   discharge,
#'   stage,
#'   data = d,
#'   measurement_sd = uncertainty_pct / 100 * discharge / 2
#' )
#' fit
#' @name variance
NULL


#' @rdname variance
#' @export
var_const <- function() {
  new_variance("const")
}


#' @rdname variance
#' @export
var_prop <- function(tol = 1e-6, maxiter = 100) {
  checkmate::assert_number(tol, lower = 0)
  checkmate::assert_count(maxiter, positive = TRUE)
  # a known variance function: no parameter to estimate, so the fitting
  # functions handle it themselves, by reweighting in rounds
  var_nlme(nlme::varPower(fixed = 1), "prop", tol = tol, maxiter = maxiter)
}


#' @rdname variance
#' @export
var_power <- function() {
  # a variance function with a parameter to estimate, by nlme::gnls()
  var_nlme(nlme::varPower(), "power")
}


# Variances that are known, one for each gauging, for one weighted fit.
# Not for users: the fits make it, for the rounds of `fit_with_scatter()`.
var_fixed <- function(var) {
  new_variance("spec", values = var)
}


#' @param x An `"rc_variance"` object.
#' @param ... Ignored.
#' @rdname variance
#' @export
print.rc_variance <- function(x, ...) {
  desc <- switch(
    x$type,
    const = "constant (the same at every flow)",
    prop = sprintf(
      "standard deviation proportional to the flow (tol = %g, maxiter = %d)",
      x$tol,
      as.integer(x$maxiter)
    ),
    power = if (is.null(x$exponent)) {
      "standard deviation proportional to a power of the flow, the power to be estimated"
    } else {
      sprintf(
        "standard deviation proportional to the flow to the power %.3g (estimated)",
        x$exponent
      )
    },
    spec = sprintf("known, for %d gaugings", length(x$values)),
    linear = ,
    sum = paste0(
      if (x$type == "sum") {
        sprintf(
          "measurement uncertainty given for %d gaugings, plus ",
          length(x$values)
        )
      },
      switch(
        scatter_shape(x),
        const = "constant scatter",
        prop = "scatter with standard deviation proportional to the flow",
        linear = "scatter with standard deviation linear in the flow"
      ),
      if (!is.null(x$scatter_sd)) {
        sprintf(
          " (estimated: %.3g + %.3g * flow)",
          x$scatter_sd[["g1"]],
          x$scatter_sd[["g2"]]
        )
      }
    )
  )
  if (x$type %in% c("const", "prop") && !is.null(x$scatter_sd)) {
    # a Bayesian fit's estimate of the scatter
    desc <- sprintf(
      "%s (estimated: %.3g%s)",
      sub(" \\(.*", "", desc),
      max(x$scatter_sd),
      if (x$type == "prop") " * flow" else ""
    )
  }
  cat("Variance:", desc, "\n")
  invisible(x)
}


#' Construct a variance scheme
#'
#' @param type `"const"`, `"prop"`, `"power"` or `"linear"`, or one the
#'   fits make: `"spec"`, variances that are known, and `"sum"`, known
#'   variances plus scatter to estimate.
#' @param ... Its settings.
#' @return An object of class `c("rc_var_<type>", "rc_variance")`.
#' @noRd
new_variance <- function(type, ...) {
  structure(
    list(type = type, ...),
    class = c(paste0("rc_var_", type), "rc_variance")
  )
}


#' A variance scheme described by an nlme variance function
#'
#' The variance as a function of the fitted values, in the terms of
#' [nlme::varFunc()], for `var_power()`, whose power [nlme::gnls()]
#' estimates; `var_prop()` is built on it too, for consistency. This is
#' internal, and not a commitment to nlme: if the estimation moves in-house,
#' it can go. A variance function with no free parameters,
#' like `var_prop()`'s, need not be fitted by [nlme::gnls()]: the fitting
#' functions reweight in rounds instead.
#'
#' @param varfunc An nlme variance function, such as [nlme::varPower()].
#' @param type The scheme's name, for printing and dispatch.
#' @param ... Further settings, such as those of the reweighting.
#' @return An `"rc_variance"` object.
#' @noRd
var_nlme <- function(varfunc, type, ...) {
  checkmate::assert_class(varfunc, "varFunc")
  new_variance(type, varfunc = varfunc, ...)
}


#' Resolve the `variance` argument of a fitting function
#'
#' Accepts an `"rc_variance"` object or the shorthand `"const"`, `"prop"`,
#' `"power"` or `"linear"`. Where the gaugings have measurement
#' uncertainties, the scheme becomes a `"sum"`: their variances, which are
#' known, plus the scheme's scatter, which is estimated. A scheme a fit
#' made, for refitting, is kept, with its variances aligned to the
#' gaugings the fit keeps.
#'
#' @param variance The argument as given.
#' @param keep Logical vector: which gaugings are kept.
#' @param fitter The fitting function, for error messages.
#' @param power_ok Whether the fitting function supports [var_power()].
#' @param measurement_sd The standard deviation of each gauging's measured
#'   discharge, one for each gauging; 0 where none is given.
#' @return An `"rc_variance"` object.
#' @noRd
resolve_variance <- function(
  variance,
  keep,
  fitter,
  power_ok = FALSE,
  measurement_sd = 0
) {
  if (is.character(variance)) {
    variance <- switch(
      rlang::arg_match0(
        variance,
        c("const", "prop", "power", "linear"),
        arg_nm = "variance"
      ),
      const = var_const(),
      prop = var_prop(),
      power = var_power(),
      linear = var_linear()
    )
  }
  if (!inherits(variance, "rc_variance")) {
    stop(
      "`variance` must be \"const\", \"prop\", \"power\", \"linear\", or ",
      "made by `var_const()`, `var_prop()`, `var_power()` or `var_linear()`.",
      call. = FALSE
    )
  }
  if (variance$type == "power" && !power_ok) {
    stop(
      "`var_power()` is available in `rc_powerlaw()` only, not in `", fitter,
      "()`: its power is estimated with `nlme::gnls()`, which `", fitter,
      "()` is not fitted with. Use `var_prop()` for a standard deviation ",
      "proportional to the flow.",
      call. = FALSE
    )
  }
  if (variance$type %in% c("spec", "sum")) {
    # made by a fit, for a refit: its variances are known already
    checkmate::assert_numeric(variance$values, len = length(keep))
    variance$values <- variance$values[keep]
    return(variance)
  }
  known <- rep_len(measurement_sd, length(keep))[keep]
  if (!any(known > 0)) {
    return(variance)
  }
  if (variance$type == "power") {
    stop(
      "`var_power()` cannot be used with `measurement_sd`, for now: its ",
      "power is estimated by `nlme::gnls()`, which cannot add known ",
      "variances to the ones it estimates. Use `var_prop()`, ",
      "`var_const()` or `var_linear()`.",
      call. = FALSE
    )
  }
  new_variance(
    "sum",
    values = known^2,
    scatter = variance$type,
    tol = variance$tol,
    maxiter = variance$maxiter
  )
}


#' Check the `measurement_sd` argument of a fitting function
#'
#' @param measurement_sd The argument, evaluated.
#' @param n The number of gaugings.
#' @return A standard deviation for each gauging. One that is missing is
#'   left for `na_action`.
#' @noRd
check_measurement_sd <- function(measurement_sd, n) {
  checkmate::assert_numeric(measurement_sd, lower = 0, finite = TRUE)
  if (!length(measurement_sd) %in% c(1L, n)) {
    stop(
      "`measurement_sd` must be one standard deviation, or one for each ",
      "gauging.",
      call. = FALSE
    )
  }
  rep_len(measurement_sd, n)
}
