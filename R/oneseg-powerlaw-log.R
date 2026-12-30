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
#' @param na_action What to do with a gauging whose stage or discharge is
#'   missing: `"error"` (the default) stops, and says how many there are;
#'   `"drop"` fits without them, and says so in a message.
#' @param ... Must be empty. Present so that every argument after it has
#'   to be named in full.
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
  # discharge and stage may name columns of `data`, or be vectors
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
  na_action <- rlang::arg_match(na_action)
  keep <- usable_gaugings(discharge, stage, NULL, na_action)
  qh <- drop_incomplete(discharge[keep], stage[keep])
  discharge <- qh$discharge
  stage <- qh$stage
  check_discharge(discharge)
  check_enough_gaugings(sum(discharge > 0), if (is.null(offset)) 3L else 2L)
  if (any(discharge == 0)) {
    # a gauging of no flow has no logarithm: it bounds the offset
    return(fit_above_no_flow(
      rc_powerlaw_log,
      discharge,
      stage,
      settings = list(offset = offset, nls_control = nls_control)
    ))
  }
  c <- offset
  if (is.null(c)) {
    # from a starting offset, with the other starting estimates from a
    # straight line on the log-log scale
    fit_from <- function(cstart) {
      lm_mod <- stats::lm(log(discharge) ~ log(stage - cstart))
      stats::nls(
        log(discharge) ~ b0 + b1 * log(stage - c),
        data = data.frame(discharge = discharge, stage = stage),
        start = list(
          b0 = unname(stats::coef(lm_mod)[1]),
          b1 = unname(stats::coef(lm_mod)[2]),
          c = cstart
        ),
        control = nls_control
      )
    }
    mod <- fit_from_offsets(fit_from, discharge, stage, offset = NULL)
    coefs <- stats::coef(mod)
    log_a <- coefs[["b0"]]
    b <- coefs[["b1"]]
    c <- coefs[["c"]]
  } else {
    if (c >= min(stage)) {
      stop("`offset` must be below every gauged stage.", call. = FALSE)
    }
    # with c known the model is linear on the log-log scale
    mod <- stats::lm(
      log(discharge) ~ log(stage - c),
      data = data.frame(discharge = discharge, stage = stage)
    )
    log_a <- unname(stats::coef(mod)[1])
    b <- unname(stats::coef(mod)[2])
  }
  rse <- summary(mod)$sigma
  resids <- stats::residuals(mod)
  a <- exp(log_a)
  # bias corrections, for the arithmetic mean
  a_nbc <- a * exp(0.5 * rse^2)
  a_dbc <- (a / length(resids)) * sum(exp(resids))
  outlist <- list(
    call = sys.call(),
    gaugings = tibble::as_tibble(qh),
    curve_parameters = list(a = a, b = b, c = c),
    a_corrected = c(nbc = a_nbc, dbc = a_dbc),
    settings = list(offset = offset, nls_control = nls_control),
    rse = rse,
    model = mod
  )
  structure(outlist, class = c("rc_powerlaw_log", "rating_curve"))
}


#' @rdname predict.rating_curve
#' @export
predict.rc_powerlaw_log <- function(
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
      # limits on the log scale, back-transformed; with c estimated, investr
      # accounts for its uncertainty, while with c known an lm does the job
      log_limits <- function(interval, level) {
        lims <- if (inherits(mod, "nls")) {
          investr::predFit(
            mod,
            newdata = stage_df,
            interval = interval,
            level = level
          )
        } else {
          stats::predict(
            mod,
            newdata = stage_df,
            interval = interval,
            level = level
          )
        }
        exp(lims[, c("lwr", "upr"), drop = FALSE])
      }
      out_df <- data.frame(
        stage = stage,
        fit = unname(exp(stats::predict(mod, newdata = stage_df)))
      )
      if (!is.null(conflev)) {
        ci_mat <- log_limits("confidence", conflev)
        colnames(ci_mat) <- c("ci_lwr", "ci_upr")
        out_df <- cbind(out_df, as.data.frame(ci_mat))
      }
      if (!is.null(predlev)) {
        pi_mat <- log_limits("prediction", predlev)
        colnames(pi_mat) <- c("pi_lwr", "pi_upr")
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
