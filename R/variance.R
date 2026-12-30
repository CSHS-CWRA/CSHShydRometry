# Variance schemes: the models of scatter a fit can assume.

#' Variance schemes for rating-curve fits
#'
#' How the variance of the gaugings about the curve is modelled. Pass one of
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
#' * `var_spec()`: the uncertainty of each gauging is known, typically
#'   as reported with it, and given directly, as a standard deviation
#'   (`sd = `) or a variance (`var = `). Alone, only the relative sizes
#'   matter: the fit estimates a common scale factor, the residual
#'   standard error, which is 1 when the gaugings scatter exactly as
#'   their uncertainties say. A new gauging has no uncertainty given, so
#'   prediction limits are returned as `NA`.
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
#' `var_linear()`; and `scale * flow^power` under `var_power()`. Under
#' `var_spec()` alone, `scale` multiplies the standard deviations given.
#'
#' @section Adding schemes:
#' Where the gaugings come with uncertainties of their own, add
#' `var_spec()` to `var_const()`, `var_prop()` or `var_linear()`, as in
#' `var_spec(sd = uncertainty_sd) + var_prop()`. The variance of each gauging
#' is then its own, as given, plus that of scatter the gaugings' own
#' uncertainties do not account for, which is estimated: for example the
#' rating shifting a little from one gauging to the next. Use this
#' whenever the uncertainties of the gaugings are known. `var_spec()` alone
#' takes the scatter to have the *shape* the uncertainties give and
#' estimates only its overall size; a sum takes the uncertainties at their
#' word, and estimates what is left.
#'
#' In a sum, the uncertainties given are absolute, not relative: `sd`
#' must be in the units of discharge, and `var` in those units squared.
#' Where the gaugings scatter no more
#' than their uncertainties say, the extra scatter is estimated as zero.
#'
#' Unlike `var_spec()` alone, a sum gives prediction limits. They are for
#' the discharge a perfect gauging would find: they include the estimated
#' scatter, but no measurement error, which is not known for a gauging yet
#' to be made.
#'
#' @section How estimated scatter is fitted by least squares:
#' Under `var_linear()` and sums, the weights depend on parameters of the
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
#' @param sd,var The uncertainty of each gauging's discharge, as a numeric
#'   vector with a value for each gauging: its standard deviation as `sd`,
#'   or its variance as `var`. Give one of them, by name. It is evaluated
#'   where `var_spec()` is called, as an ordinary argument, not looked up
#'   in the fit's `data`; write `sauze$uncertainty_sd`, not
#'   `uncertainty_sd`. A gauging whose value is missing cannot be used:
#'   see the fitting functions' `na_action`.
#' @param ... Not used: `sd` and `var` must be named.
#' @param tol Convergence tolerance: the reweighting stops once no fitted
#'   discharge changes by more than this fraction from one round to the next.
#' @param maxiter Maximum number of reweighting rounds.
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
#' # each gauging's reported uncertainty, as a standard deviation
#' d <- thompson[!is.na(thompson$uncertainty_pct), ]
#' d$uncertainty_sd <- d$uncertainty_pct / 100 * d$discharge / 2
#' rc_powerlaw(discharge, stage, data = d, variance = var_spec(sd = d$uncertainty_sd))
#'
#' # the reported uncertainties, plus scatter they do not account for
#' fit <- rc_powerlaw(
#'   discharge,
#'   stage,
#'   data = d,
#'   variance = var_spec(sd = d$uncertainty_sd) + var_prop()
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


#' @rdname variance
#' @export
var_spec <- function(..., sd, var) {
  rlang::check_dots_empty()
  rlang::check_exclusive(sd, var)
  values <- if (missing(var)) {
    checkmate::assert_numeric(sd, min.len = 1L, lower = 0)
    sd^2
  } else {
    checkmate::assert_numeric(var, min.len = 1L, lower = 0)
    var
  }
  if (any(values == 0, na.rm = TRUE)) {
    stop("The values of `var_spec()` must be positive.", call. = FALSE)
  }
  new_variance("spec", values = values)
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
    spec = sprintf("specified, for %d gaugings", length(x$values)),
    linear = ,
    sum = paste0(
      if (x$type == "sum") {
        sprintf("specified, for %d gaugings, plus ", length(x$values))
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
#' @param type `"const"`, `"prop"`, `"power"` or `"spec"`.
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
#' Accepts an `"rc_variance"` object or the shorthand `"const"`, `"prop"` or
#' `"power"`, and, for specified variances, drops those of gaugings with a
#' missing stage or discharge, so that the variances stay aligned with the
#' gaugings the fit keeps.
#'
#' @param variance The argument as given.
#' @param keep Logical vector: which gaugings are kept.
#' @param fitter The fitting function, for error messages.
#' @param power_ok Whether the fitting function supports [var_power()].
#' @return An `"rc_variance"` object.
#' @noRd
resolve_variance <- function(variance, keep, fitter, power_ok = FALSE) {
  if (is.character(variance)) {
    variance <- switch(
      rlang::arg_match0(
        variance,
        c("const", "prop", "power", "linear", "spec"),
        arg_nm = "variance"
      ),
      const = var_const(),
      prop = var_prop(),
      power = var_power(),
      linear = var_linear(),
      spec = stop(
        "`variance = \"spec\"` needs each gauging's uncertainty: use ",
        "`var_spec(sd = )` or `var_spec(var = )`.",
        call. = FALSE
      )
    )
  }
  if (!inherits(variance, "rc_variance")) {
    stop(
      "`variance` must be \"const\", \"prop\", \"power\", \"linear\", or ",
      "made by `var_const()`, `var_prop()`, `var_power()`, `var_linear()` ",
      "or `var_spec()`.",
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
    checkmate::assert_numeric(
      variance$values,
      len = length(keep),
      .var.name = "the values of var_spec()"
    )
    variance$values <- variance$values[keep]
  }
  variance
}
