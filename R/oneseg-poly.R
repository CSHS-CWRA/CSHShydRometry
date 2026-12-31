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
#' @inheritParams rc_powerlaw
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
  # -- The arguments. `discharge`, `stage`, `measurement_sd` and `date`
  # may be vectors, or use the columns of `data`.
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

  # -- The gaugings with nothing missing, and the variance scheme, which
  # holds their measurement uncertainties.
  na_action <- rlang::arg_match(na_action)
  measurement_sd <- check_measurement_sd(measurement_sd, length(discharge))
  keep <- usable_gaugings(discharge, stage, measurement_sd, na_action)
  variance <- resolve_variance(
    variance,
    keep = keep,
    fitter = "rc_poly",
    measurement_sd = measurement_sd
  )
  discharge <- discharge[keep]
  stage <- stage[keep]
  check_enough_gaugings(length(discharge), degree + 1L)

  # the arguments to fit these gaugings again with, as the bootstrap does
  settings <- list(degree = degree, variance = variance)

  # -- A fit made by fitting more than once, each time by this function:
  # scatter estimated beside variances that are known.
  if (has_scatter(variance)) {
    return(fit_with_scatter(rc_poly, discharge, stage, settings))
  }

  # -- The curve, as lm() takes it and as nls() does:
  # discharge ~ stage + I(stage*stage) + ..., and
  # discharge ~ b0 + b1*stage + b2*stage^2 + ...
  gaugings <- data.frame(discharge = discharge, stage = stage)
  names <- paste0("b", 0:degree)
  lm_formula <- "discharge ~ stage"
  nls_formula <- "discharge ~ b0 + b1*stage"
  product <- "stage"
  for (i in seq_len(degree)[-1]) {
    product <- paste0(product, "*stage")
    lm_formula <- paste0(lm_formula, " + I(", product, ")")
    nls_formula <- paste0(nls_formula, " + b", i, "*stage^", i)
  }
  lm_formula <- stats::as.formula(lm_formula)
  nls_formula <- stats::as.formula(nls_formula)

  # -- The fit.
  irls <- NULL
  if (variance$type == "prop") {
    # Weights that depend on the curve, the reciprocal of its square:
    # found by reweighting in rounds from the unweighted fit. The rounds
    # are fitted by nls(), each from the estimates of the one before.
    unweighted <- stats::lm(lm_formula, data = gaugings)
    reweighted <- reweight_in_rounds(
      function(wts, start) {
        stats::nls(
          nls_formula,
          data = cbind(gaugings, wts = wts),
          weights = wts,
          start = start
        )
      },
      yp = as.numeric(stats::predict(unweighted)),
      start = stats::setNames(as.list(stats::coef(unweighted)), names),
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
    model <- stats::lm(
      lm_formula,
      data = cbind(gaugings, wts = wts),
      weights = wts
    )
  }
  structure(
    list(
      call = sys.call(),
      gaugings = tibble::as_tibble(gaugings),
      curve_parameters = stats::setNames(
        as.list(unname(stats::coef(model))),
        names
      ),
      settings = settings,
      weights_used = wts,
      irls = irls,
      variance = variance,
      rse = summary(model)$sigma,
      model = model
    ),
    class = c("rc_poly", "rating_curve")
  )
}
