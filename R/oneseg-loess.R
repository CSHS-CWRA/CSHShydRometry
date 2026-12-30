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
  # error checks
  # discharge and stage may use columns of `data`, or be vectors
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
  # the variance scheme, with the measurement uncertainties of the
  # gaugings that remain
  na_action <- rlang::arg_match(na_action)
  measurement_sd <- check_measurement_sd(measurement_sd, length(discharge))
  keep <- usable_gaugings(discharge, stage, measurement_sd, na_action)
  weighting <- resolve_variance(
    variance,
    keep = keep,
    fitter = "rc_loess",
    measurement_sd = measurement_sd
  )
  discharge <- discharge[keep]
  stage <- stage[keep]
  if (has_scatter(weighting)) {
    return(fit_with_scatter(
      rc_loess,
      discharge,
      stage,
      variance = weighting,
      settings = list(degree = degree, span = span, extrapolate = extrapolate)
    ))
  }
  wts_code <- weighting$type
  # the engine fits with weights, the reciprocals of the variances
  wts <- if (weighting$type == "spec") 1 / weighting$values
  # remove missing observations
  qh <- drop_incomplete(discharge, stage)
  discharge <- qh$discharge
  stage <- qh$stage
  # fit a loess curve with the given weights (the reweighting helper passes
  # starting values too, which loess does not need)
  # loess's default surface, "interpolate", gives NA outside the range of
  # the gaugings; "direct" computes the local fit at any stage, and so
  # extrapolates. This is documented in ?predict.loess, not ?loess.control.
  surface <- if (extrapolate) "direct" else "interpolate"
  fit_lo <- function(wts, start = NULL) {
    stats::loess(
      discharge ~ stage,
      data = data.frame(discharge = discharge, stage = stage, wts = wts),
      weights = wts,
      degree = degree,
      span = span,
      control = stats::loess.control(surface = surface)
    )
  }
  irls <- NULL
  if (wts_code == "prop") {
    # proportional weights, by iterative reweighting from the unweighted fit
    unweighted <- fit_lo(rep(1, length(discharge)))
    res <- reweight_in_rounds(
      fit_lo,
      yp = as.numeric(stats::predict(unweighted)),
      start = NULL,
      tol = weighting$tol,
      maxiter = weighting$maxiter
    )
    mod_lo <- res$model
    wts <- res$weights
    irls <- res$irls
  } else {
    if (wts_code == "const") {
      wts <- rep(1, length(discharge))
    }
    mod_lo <- fit_lo(wts)
  }
  qh <- tibble::as_tibble(qh)
  outlist <- list(
    call = sys.call(),
    gaugings = qh,
    curve_parameters = list(),
    settings = list(
      degree = degree,
      span = span,
      extrapolate = extrapolate,
      variance = weighting
    ),
    weights_used = wts,
    irls = irls,
    variance = weighting,
    enp = mod_lo$enp,
    rse = mod_lo$s,
    model = mod_lo
  )
  structure(outlist, class = c("rc_loess", "rating_curve"))
}


#' @rdname predict.rating_curve
#' @export
predict.rc_loess <- function(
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
    dry = FALSE,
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
      # se.fit is the standard error of the fitted curve, not of a new gauging
      # (?predict.loess calls it `se`, but the element is named se.fit). Loess
      # is a linear smoother, and se.fit equals residual.scale times the root
      # sum of squares of the smoother weights, each divided by its gauging's
      # weight; it leaves out any smoothing bias.
      lo_pred <- stats::predict(mod, se = TRUE, newdata = stage_df)
      fit <- unname(lo_pred[["fit"]])
      se <- unname(lo_pred[["se.fit"]])
      out_df <- data.frame(stage = stage, fit = fit)
      half <- function(level, sd) {
        stats::qt(0.5 + 0.5 * level, residual_df(object)) * sd
      }
      if (!is.null(conflev)) {
        out_df$ci_lwr <- fit - half(conflev, se)
        out_df$ci_upr <- fit + half(conflev, se)
      }
      if (!is.null(predlev)) {
        # a new gauging adds its scatter, as the variance scheme gives it
        sd_new <- sqrt(se^2 + scatter_sd(object, fit)^2)
        out_df$pi_lwr <- fit - half(predlev, sd_new)
        out_df$pi_upr <- fit + half(predlev, sd_new)
      }
      out_df <- tibble::as_tibble(out_df)
      if (include_pred_sd) {
        out_df <- add_pred_sd(out_df, object)
      }
      out_df
    }
  )
}
