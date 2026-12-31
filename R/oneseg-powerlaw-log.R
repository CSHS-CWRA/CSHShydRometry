# Power law fitted by least squares on the log-log scale.

#' Fit a power-law rating curve on the log-log scale
#'
#' Fits the power law \eqn{Q = a (h - c)^b} by least squares on the log-log
#' scale, `log(discharge) ~ log(a) + b * log(stage - c)`. Equal scatter on that
#' scale means the scatter in discharge is proportional to the flow, and the
#' back-transformed curve estimates the geometric mean discharge at each stage
#' (also the median, when the scatter on the log scale is symmetric).
#'
#' @section What the curve estimates:
#' The geometric mean is below the arithmetic mean, by a factor that grows
#' with the scatter: about 0.05% when the scatter is 3% of the discharge,
#' 0.5% when it is 10%, and 2% when it is 20%. If the discharge record will
#' be summed or averaged, as for daily means, volumes or loads, the
#' arithmetic mean is the one wanted, because the shortfall is the same at
#' every time step and does not average out. Fit on the original scale
#' instead, with `rc_powerlaw(variance = "prop")`, which assumes the same
#' scatter, or use `a_corrected` (see "Value"). For one discharge at one
#' time, the geometric mean is a fair typical value.
#'
#' @section The offset:
#' \eqn{c} is the offset: for a single power law, the stage at which the flow
#' would stop. When it is estimated, the fit is nonlinear in \eqn{c} and is
#' made with [stats::nls()]. When it is given, through `offset`, the
#' model is linear in its remaining parameters on the log-log scale and is
#' fitted with [stats::lm()], and the limits from [predict()] carry no
#' uncertainty in \eqn{c}. Fixing \eqn{c} at the value estimated by a first
#' fit, as in the examples, treats an estimated \eqn{c} as known: the curve
#' is the same, but the limits are narrower than they should be, because the
#' uncertainty in \eqn{c} is left out.
#'
#' @section Variance:
#' There is no `variance` argument, and no `measurement_sd`. Equal scatter on the log scale already
#' means a standard deviation proportional to the flow, which is usually why
#' one would model the variance of a fit on the original scale, so it is not
#' implemented here. Taking logs does not always even out the scatter
#' completely, though, and a variance scheme on the log scale could still be
#' useful; check the residuals of the fit.
#'
#' @inheritParams rc_powerlaw
#' @param na_action What to do with a gauging whose stage or discharge is
#'   missing: `"error"` (the default) stops, and says how many there are;
#'   `"drop"` fits without them, and says so in a message.
#' @param offset The offset, \eqn{c} in the formula: `NULL` (the default) to
#'   estimate it, or a known value, below every gauged stage, to hold it
#'   fixed.
#' @param nls_control Settings for [stats::nls()], as from [stats::nls.control()].
#'   Used only when the offset is estimated.
#' @section Gaugings of no flow:
#' A gauging with a discharge of zero has no logarithm, and is exact on
#' this scale: it holds the offset at or above its stage. See "Gaugings
#' of no flow" in [rc_powerlaw()].
#'
#' @return An `rc_powerlaw_log` object; see [rating_curve] for its contents. The
#'   back-transformed coefficient `a` estimates the geometric mean discharge;
#'   `a_corrected` holds two bias-corrected versions for the arithmetic mean:
#'   `nbc`, assuming lognormal errors, and `dbc`, Duan's smearing estimate.
#' @seealso [predict()][predict.rating_curve] for discharge at given stages,
#'   with confidence and prediction limits.
#' @examples
#' fit <- rc_powerlaw_log(discharge, stage, data = thompson)
#' coef(fit)
#' predict(fit, new_stage = c(1, 3, 6), conflev = 0.95)
#'
#' # the offset known, say from a survey of the control
#' rc_powerlaw_log(discharge, stage, data = thompson, offset = -1.3)
#'
#' # c estimated, then treated as known: the same curve, with narrower limits
#' # that leave out the uncertainty in c
#' fixed <- rc_powerlaw_log(
#'   discharge,
#'   stage,
#'   data = thompson,
#'   offset = fit$curve_parameters$c
#' )
#' predict(fixed, new_stage = c(1, 3, 6), conflev = 0.95)
#' @export
rc_powerlaw_log <- function(
  discharge,
  stage,
  ...,
  data = NULL,
  date = NULL,
  na_action = c("error", "drop"),
  offset = NULL,
  nls_control = stats::nls.control(maxiter = 1000, tol = 1e-6)
) {
  # -- The arguments. `discharge`, `stage` and `date` may be vectors, or
  # use the columns of `data`.
  if ("variance" %in% names(match.call(expand.dots = FALSE)$...)) {
    stop(
      "`rc_powerlaw_log()` has no `variance` argument: it is not implemented ",
      "for the log-scale fit. Equal scatter on the log scale already means ",
      "a standard deviation proportional to the flow, which is usually the ",
      "reason to model the variance. To model it on the original scale, use ",
      "`rc_powerlaw()`.",
      call. = FALSE
    )
  }
  check_data_not_first(rlang::enquo(discharge), "rc_powerlaw_log")
  rlang::check_dots_empty()
  checkmate::assert_data_frame(data, null.ok = TRUE)
  rlang::check_required(discharge)
  rlang::check_required(stage)
  discharge <- rlang::eval_tidy(rlang::enquo(discharge), data)
  stage <- rlang::eval_tidy(rlang::enquo(stage), data)
  date <- rlang::eval_tidy(rlang::enquo(date), data)
  if (!is.null(date)) {
    return(fit_keeping_dates(rc_powerlaw_log, as.list(environment())))
  }
  checkmate::assert_numeric(discharge, min.len = 1L)
  checkmate::assert_numeric(stage, len = length(discharge))
  checkmate::assert_number(offset, null.ok = TRUE, finite = TRUE)
  checkmate::assert_list(nls_control, names = "named")

  # -- The gaugings with nothing missing.
  na_action <- rlang::arg_match(na_action)
  keep <- usable_gaugings(discharge, stage, NULL, na_action)
  discharge <- discharge[keep]
  stage <- stage[keep]
  check_discharge(discharge)
  check_enough_gaugings(sum(discharge > 0), if (is.null(offset)) 3L else 2L)
  # the arguments to fit these gaugings again with, as the bootstrap does
  settings <- list(offset = offset, nls_control = nls_control)
  if (any(discharge == 0)) {
    # a gauging of no flow has no logarithm: it bounds the offset
    return(fit_above_no_flow(rc_powerlaw_log, discharge, stage, settings))
  }

  # -- The fit, of log(discharge) = log(a) + b log(stage - c).
  gaugings <- data.frame(discharge = discharge, stage = stage)
  if (is.null(offset)) {
    # from a starting offset, with the other starting values from a
    # straight line on the log-log scale
    fit_from <- function(cstart) {
      line <- stats::lm(log(discharge) ~ log(stage - cstart))
      stats::nls(
        log(discharge) ~ log_a + b * log(stage - c),
        data = gaugings,
        start = list(
          log_a = unname(stats::coef(line)[1]),
          b = unname(stats::coef(line)[2]),
          c = cstart
        ),
        control = nls_control
      )
    }
    model <- fit_from_offsets(fit_from, discharge, stage, offset = NULL)
  } else {
    if (offset >= min(stage)) {
      stop("`offset` must be below every gauged stage.", call. = FALSE)
    }
    # with the offset known, the curve is a straight line on the log-log
    # scale; the offset enters it as a number
    line <- eval(bquote(log(discharge) ~ log(stage - .(offset))))
    model <- stats::lm(line, data = gaugings)
  }
  # log(a), then b, then the offset where it was estimated
  estimate <- unname(stats::coef(model))
  a <- exp(estimate[1])
  rse <- summary(model)$sigma
  structure(
    list(
      call = sys.call(),
      gaugings = tibble::as_tibble(gaugings),
      curve_parameters = list(
        a = a,
        b = estimate[2],
        c = if (is.null(offset)) estimate[3] else offset
      ),
      # for the arithmetic mean: assuming lognormal scatter, and by Duan's
      # smearing of the residuals
      a_corrected = c(
        nbc = a * exp(0.5 * rse^2),
        dbc = a * mean(exp(stats::residuals(model)))
      ),
      settings = settings,
      rse = rse,
      model = model
    ),
    class = c("rc_powerlaw_log", "rating_curve")
  )
}
