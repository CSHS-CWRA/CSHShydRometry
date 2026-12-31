# Loess rating curve.

#' Fit a rating curve with a loess smoother
#'
#' Draws a smooth curve through the gaugings by local regression
#' ([stats::loess()]): at each stage, a low-degree polynomial fitted to
#' the gaugings nearby. It assumes no form for the curve, which makes it
#' the fit to compare others against: where a power law departs from the
#' loess curve, the power law may be the wrong shape. Fitted to a long
#' record, it also gives a reference curve for [plot_time()], to see
#' whether the rating has shifted over the years.
#'
#' A loess curve has no parameters to report and no hydraulics behind it.
#' It needs gaugings throughout the range of stage, says little beyond
#' them, and can fall as the stage rises where gaugings are sparse, which
#' printing the fit and [rating_table()] point out. Prefer a power law
#' for the rating itself, where one fits.
#'
#' @inheritParams rc_powerlaw
#' @param degree Degree of local polynomials (1 or 2).
#' @param span Smoothing parameter, passed to `stats::loess()`.
#' @param extrapolate Single logical; allow extrapolation beyond the
#'   observed stage range? Default is `TRUE`. If `FALSE`, predictions outside
#'   the range of the gaugings are `NA`. (This sets loess's `surface` to
#'   `"direct"` or `"interpolate"`; see [stats::predict.loess()].)
#' @param variance `r lifecycle::badge("experimental")` How the gaugings
#'   scatter about the curve, beyond any `measurement_sd`: `var_prop()`
#'   (or `"prop"`, the default), `var_const()` (or `"const"`) or
#'   `var_linear()` (or `"linear"`). See [variance]. Under `var_prop()`
#'   the loess curve is refitted in rounds, like the parametric fits.
#' @return An `rc_loess` object; see [rating_curve] for its contents. A loess
#'   curve has no parameters, so `curve_parameters` is an empty list.
#' @seealso [predict()][predict.rating_curve] for discharge at given stages,
#'   with confidence and prediction limits.
#' @examples
#' fit <- rc_loess(discharge, stage, data = thompson)
#' predict(fit, new_stage = c(1, 3, 6), conflev = 0.95)
#' @export
rc_loess <- function(
  discharge,
  stage,
  ...,
  data = NULL,
  date = NULL,
  na_action = c("error", "drop"),
  measurement_sd = 0,
  degree = 2,
  span = 0.75,
  extrapolate = TRUE,
  variance = var_prop()
) {
  # -- The arguments. `discharge`, `stage`, `measurement_sd` and `date`
  # may be vectors, or use the columns of `data`.
  check_data_not_first(rlang::enquo(discharge), "rc_loess")
  rlang::check_dots_empty()
  checkmate::assert_data_frame(data, null.ok = TRUE)
  rlang::check_required(discharge)
  rlang::check_required(stage)
  discharge <- rlang::eval_tidy(rlang::enquo(discharge), data)
  stage <- rlang::eval_tidy(rlang::enquo(stage), data)
  measurement_sd <- rlang::eval_tidy(rlang::enquo(measurement_sd), data)
  date <- rlang::eval_tidy(rlang::enquo(date), data)
  if (!is.null(date)) {
    return(fit_keeping_dates(rc_loess, as.list(environment())))
  }
  checkmate::assert_numeric(discharge, min.len = 1L)
  checkmate::assert_numeric(stage, len = length(discharge))

  # -- The gaugings with nothing missing, and the variance scheme, which
  # holds their measurement uncertainties.
  na_action <- rlang::arg_match(na_action)
  measurement_sd <- check_measurement_sd(measurement_sd, length(discharge))
  keep <- usable_gaugings(discharge, stage, measurement_sd, na_action)
  variance <- resolve_variance(
    variance,
    keep = keep,
    fitter = "rc_loess",
    measurement_sd = measurement_sd
  )
  discharge <- discharge[keep]
  stage <- stage[keep]
  # the arguments to fit these gaugings again with, as the bootstrap does
  settings <- list(
    degree = degree,
    span = span,
    extrapolate = extrapolate,
    variance = variance
  )

  # -- A fit made by fitting more than once, each time by this function:
  # scatter estimated beside variances that are known.
  if (has_scatter(variance)) {
    return(fit_with_scatter(rc_loess, discharge, stage, settings))
  }

  # -- The curve. loess's default surface, "interpolate", gives NA
  # outside the range of the gaugings; "direct" computes the local fit at
  # any stage, and so extrapolates. This is documented in ?predict.loess,
  # not ?loess.control.
  gaugings <- data.frame(discharge = discharge, stage = stage)
  surface <- if (extrapolate) "direct" else "interpolate"
  # `start` is for reweight_in_rounds(), which passes one; loess needs none
  fit_loess <- function(wts, start = NULL) {
    stats::loess(
      discharge ~ stage,
      data = cbind(gaugings, wts = wts),
      weights = wts,
      degree = degree,
      span = span,
      control = stats::loess.control(surface = surface)
    )
  }

  # -- The fit.
  irls <- NULL
  if (variance$type == "prop") {
    # weights that depend on the curve, the reciprocal of its square:
    # found by reweighting in rounds from the unweighted fit
    unweighted <- fit_loess(rep(1, length(discharge)))
    reweighted <- reweight_in_rounds(
      fit_loess,
      yp = as.numeric(stats::predict(unweighted)),
      start = NULL,
      tol = variance$tol,
      maxiter = variance$maxiter
    )
    model <- reweighted$model
    wts <- reweighted$weights
    irls <- reweighted$irls
  } else {
    # weights that are known, the reciprocals of the variances: one
    # weighted fit
    wts <- if (variance$type == "const") 1 else 1 / variance$values
    wts <- rep_len(wts, length(discharge))
    model <- fit_loess(wts)
  }
  structure(
    list(
      call = sys.call(),
      gaugings = tibble::as_tibble(gaugings),
      curve_parameters = list(),
      settings = settings,
      weights_used = wts,
      irls = irls,
      variance = variance,
      enp = model$enp,
      rse = model$s,
      model = model
    ),
    class = c("rc_loess", "rating_curve")
  )
}
