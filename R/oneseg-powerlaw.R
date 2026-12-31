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
  # -- The arguments. `discharge`, `stage`, `measurement_sd` and `date`
  # may be vectors, or use the columns of `data`.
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

  # -- The gaugings with nothing missing, and the variance scheme, which
  # holds their measurement uncertainties.
  na_action <- rlang::arg_match(na_action)
  measurement_sd <- check_measurement_sd(measurement_sd, length(discharge))
  keep <- usable_gaugings(discharge, stage, measurement_sd, na_action)
  variance <- resolve_variance(
    variance,
    keep = keep,
    fitter = "rc_powerlaw",
    power_ok = TRUE,
    measurement_sd = measurement_sd
  )
  discharge <- discharge[keep]
  stage <- stage[keep]
  check_discharge(discharge)
  flowing <- discharge > 0
  check_enough_gaugings(sum(flowing), if (is.null(offset)) 3L else 2L)

  # the arguments to fit these gaugings again with, as the bootstrap does
  settings <- list(
    variance = variance,
    offset = offset,
    nls_control = nls_control
  )

  # -- Fits made by fitting more than once, each time by this function:
  # scatter estimated beside variances that are known, and gaugings of no
  # flow taken as exact.
  if (has_scatter(variance)) {
    return(fit_with_scatter(rc_powerlaw, discharge, stage, settings))
  }
  if (any(!flowing) && variance$type %in% c("prop", "power")) {
    # the scatter vanishes with the flow: a gauging of no flow is exact
    return(fit_above_no_flow(rc_powerlaw, discharge, stage, settings))
  }
  if (!is.null(offset) && offset >= min(stage[flowing])) {
    stop(
      "`offset` must be below every gauged stage with flow.",
      call. = FALSE
    )
  }

  # -- The curve, which gives no flow at or below the offset. A given
  # offset enters it as a number, not a parameter.
  gaugings <- data.frame(discharge = discharge, stage = stage)
  formula <- if (is.null(offset)) {
    discharge ~ a * pmax(stage - c, 0)^b
  } else {
    eval(bquote(discharge ~ a * pmax(stage - .(offset), 0)^b))
  }
  fit_nls <- function(wts, start) {
    stats::nls(
      formula,
      data = cbind(gaugings, wts = wts),
      weights = wts,
      start = start,
      control = nls_control
    )
  }

  # -- The fit, from a starting offset. The other starting values come
  # from a straight line on the log-log scale, among the gaugings with
  # flow.
  fit_from <- function(cstart) {
    line <- stats::lm(
      log(discharge[flowing]) ~ log(stage[flowing] - cstart)
    )
    astart <- unname(exp(stats::coef(line)[1]))
    bstart <- unname(stats::coef(line)[2])
    start <- list(a = astart, b = bstart)
    if (is.null(offset)) {
      start$c <- cstart
    }
    if (variance$type %in% c("const", "spec")) {
      # weights that are known, the reciprocals of the variances: one
      # weighted fit
      wts <- if (variance$type == "const") 1 else 1 / variance$values
      wts <- rep_len(wts, length(discharge))
      return(list(
        model = fit_nls(wts, start),
        weights = wts,
        irls = NULL,
        variance = variance
      ))
    }
    # Weights that depend on the curve: under var_prop(), the reciprocal
    # of its square, found by reweighting in rounds from the log-log
    # curve. Under var_power() that is where the next step starts from.
    rounds <- if (variance$type == "prop") variance else var_prop()
    reweighted <- reweight_in_rounds(
      fit_nls,
      yp = astart * (stage - cstart)^bstart,
      start = start,
      tol = rounds$tol,
      maxiter = rounds$maxiter
    )
    if (variance$type == "prop") {
      return(c(reweighted, list(variance = variance)))
    }
    # var_power(): the power is estimated with the curve, by generalised
    # least squares
    model <- nlme::gnls(
      formula,
      data = gaugings,
      start = as.list(stats::coef(reweighted$model)),
      weights = variance$varfunc,
      control = nlme::gnlsControl(maxIter = 1e5, minScale = 1e-5)
    )
    variance$exponent <- unname(stats::coef(
      model$modelStruct$varStruct,
      unconstrained = FALSE
    ))
    list(
      model = model,
      weights = 1 / as.numeric(stats::fitted(model))^(2 * variance$exponent),
      irls = NULL,
      variance = variance
    )
  }
  best <- fit_from_offsets(
    fit_from,
    discharge[flowing],
    stage[flowing],
    offset
  )
  model <- best$model
  estimate <- stats::coef(model)
  structure(
    list(
      call = sys.call(),
      gaugings = tibble::as_tibble(gaugings),
      curve_parameters = list(
        a = estimate[["a"]],
        b = estimate[["b"]],
        c = if (is.null(offset)) estimate[["c"]] else offset
      ),
      settings = settings,
      weights_used = best$weights,
      irls = best$irls,
      # with the power, where it was estimated
      variance = best$variance,
      rse = summary(model)$sigma,
      model = model
    ),
    class = c("rc_powerlaw", "rating_curve")
  )
}
