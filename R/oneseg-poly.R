# Polynomial rating curve.

#' Fit a polynomial rating curve
#'
#' Fits discharge as a polynomial in stage,
#' `b0 + b1 stage + b2 stage^2 + ...`, by least squares. A polynomial is
#' a curve of convenience: it can follow gaugings that no single power
#' law fits, but nothing in the hydraulics says the rating has this form.
#' It needs gaugings throughout the range of stage, and should not be
#' used beyond them, where it can turn, fall as the stage rises, or go
#' below zero. Printing the fit and [rating_table()] say so when it does.
#' Keep the degree low: each degree is one more parameter to estimate,
#' and a high degree follows the scatter of the gaugings, not the river.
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
#' @param degree The degree of the polynomial: a positive whole number,
#'   2 by default. There must be more gaugings than `degree + 1`.
#' @param variance `r lifecycle::badge("experimental")` How the gaugings
#'   scatter about the curve, beyond any `measurement_sd`: `var_prop()`
#'   (or `"prop"`, the default), `var_const()` (or `"const"`) or
#'   `var_linear()` (or `"linear"`). See [variance].
#' @return An `rc_poly` object; see [rating_curve] for its contents. The
#'   coefficients are named `b0`, `b1`, ... by power of `stage`.
#' @seealso [predict()][predict.rating_curve] for discharge at given stages,
#'   with confidence and prediction limits.
#' @examples
#' fit <- rc_poly(discharge, stage, data = thompson, degree = 2)
#' predict(fit, new_stage = c(1, 3, 6), conflev = 0.95)
#' @export
rc_poly <- function(
  discharge,
  stage,
  ...,
  data = NULL,
  date = NULL,
  na_action = c("error", "drop"),
  measurement_sd = 0,
  degree = 2,
  variance = var_prop()
) {
  # error checks and warnings
  # discharge and stage may use columns of `data`, or be vectors
  check_data_not_first(rlang::enquo(discharge), "rc_poly")
  rlang::check_dots_empty()
  checkmate::assert_data_frame(data, null.ok = TRUE)
  rlang::check_required(discharge)
  rlang::check_required(stage)
  discharge <- rlang::eval_tidy(rlang::enquo(discharge), data)
  stage <- rlang::eval_tidy(rlang::enquo(stage), data)
  measurement_sd <- rlang::eval_tidy(rlang::enquo(measurement_sd), data)
  date <- rlang::eval_tidy(rlang::enquo(date), data)
  if (!is.null(date)) {
    return(fit_keeping_dates(rc_poly, as.list(environment())))
  }
  checkmate::assert_numeric(discharge, min.len = 1L)
  checkmate::assert_numeric(stage, len = length(discharge))
  checkmate::assert_count(degree, positive = TRUE)
  # the variance scheme, with the measurement uncertainties of the
  # gaugings that remain
  na_action <- rlang::arg_match(na_action)
  measurement_sd <- check_measurement_sd(measurement_sd, length(discharge))
  keep <- usable_gaugings(discharge, stage, measurement_sd, na_action)
  weighting <- resolve_variance(
    variance,
    keep = keep,
    fitter = "rc_poly",
    measurement_sd = measurement_sd
  )
  discharge <- discharge[keep]
  stage <- stage[keep]
  check_enough_gaugings(length(discharge), degree + 1L)
  if (has_scatter(weighting)) {
    return(fit_with_scatter(
      rc_poly,
      discharge,
      stage,
      variance = weighting,
      settings = list(degree = degree)
    ))
  }
  wts_code <- weighting$type
  # the engine fits with weights, the reciprocals of the variances
  wts <- if (weighting$type == "spec") 1 / weighting$values

  # remove missing observations
  qh <- drop_incomplete(discharge, stage)
  discharge <- qh$discharge
  stage <- qh$stage
  qh_fit <- data.frame(discharge = discharge, stage = stage)
  irls <- NULL

  # lm model formula
  lm_modform <- "discharge ~ stage"
  term <- "stage"
  for (i in seq_len(degree)[-1]) {
    term <- paste0(term, "*stage")
    lm_modform <- paste0(lm_modform, " + I(", term, ")")
  }

  # fit model
  if (wts_code == "const") {
    # use ols to determine optimal parameters
    mod_poly <- stats::lm(formula = lm_modform, data = qh_fit)
    mod_sum <- summary(mod_poly)
  } else if (wts_code == "spec") {
    # use specified weights
    checkmate::assert_numeric(wts, len = length(discharge), .var.name = "wts")
    mod_poly <- stats::lm(
      formula = lm_modform,
      weights = wts,
      data = cbind(qh_fit, wts = wts)
    )
    mod_sum <- summary(mod_poly)
  } else {
    # proportional weights, by iterative reweighting from the unweighted fit
    mod_ols <- stats::lm(formula = lm_modform, data = qh_fit)

    # create model formula for nls fit
    nls_modform <- "discharge ~ b0 + b1*stage"
    for (i in seq_len(degree)[-1]) {
      nls_modform <- paste0(nls_modform, " + b", i, "*stage^", i)
    }
    nls_modform <- stats::as.formula(nls_modform)

    # starting values from the unweighted fit
    startlist <- as.list(unname(stats::coef(mod_ols)))
    names(startlist) <- paste0("b", 0:degree)

    fit_fun <- function(wts, start) {
      stats::nls(
        formula = nls_modform,
        weights = wts,
        data = cbind(qh_fit, wts = wts),
        start = start
      )
    }
    res <- reweight_in_rounds(
      fit_fun,
      yp = as.numeric(stats::predict(mod_ols)),
      start = startlist,
      tol = weighting$tol,
      maxiter = weighting$maxiter
    )
    mod_poly <- res$model
    wts <- res$weights
    irls <- res$irls
    mod_sum <- summary(mod_poly)
  }
  if (wts_code == "const") {
    wts <- rep(1, length(discharge))
  }
  coefs <- unname(stats::coef(mod_poly))
  pars <- as.list(coefs)
  names(pars) <- paste0("b", 0:degree)
  qh <- tibble::as_tibble(qh)
  outlist <- list(
    call = sys.call(),
    gaugings = qh,
    curve_parameters = pars,
    settings = list(degree = degree, variance = weighting),
    weights_used = wts,
    irls = irls,
    variance = weighting,
    rse = mod_sum$sigma,
    model = mod_poly
  )
  structure(outlist, class = c("rc_poly", "rating_curve"))
}


#' @rdname predict.rating_curve
#' @export
predict.rc_poly <- function(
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
      predlim <- !is.null(predlev)
      conflim <- !is.null(conflev)
      wts_code <- object$settings$variance$type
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
      yvec <- unname(stats::predict(mod, newdata = stage_df))
      out_df <- data.frame(stage = stage, fit = yvec)
      if (conflim) {
        if (wts_code != "prop") {
          ci_mat <- stats::predict(
            mod,
            newdata = stage_df,
            interval = "confidence",
            level = conflev
          )
        } else {
          # proportional weights: the same limits as for rc_powerlaw()
          ci_mat <- nlspw_limits(
            mod,
            type = "confidence",
            level = conflev,
            stage = stage
          )
        }
        ci_mat <- ci_mat[, c("lwr", "upr"), drop = FALSE]
        colnames(ci_mat) <- paste0("ci_", colnames(ci_mat))
        out_df <- cbind(out_df, as.data.frame(ci_mat))
      }
      if (predlim) {
        if (wts_code == "const") {
          pi_mat <- stats::predict(
            mod,
            newdata = stage_df,
            interval = "prediction",
            level = predlev
          )
        } else {
          # proportional weights: the same limits as for rc_powerlaw()
          pi_mat <- nlspw_limits(
            mod,
            type = "prediction",
            level = predlev,
            stage = stage
          )
        }
        pi_mat <- pi_mat[, c("lwr", "upr"), drop = FALSE]
        colnames(pi_mat) <- paste0("pi_", colnames(pi_mat))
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
