# Power law fitted by least squares on the original scale.

#' Fit a power-law rating curve on the original scale
#'
#' Fits the power law \eqn{Q = a (h - c)^b} by nonlinear least squares on the
#' original scale of discharge, with the scatter of the gaugings modelled as
#' set by `variance`. The curve estimates the mean discharge at each stage.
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
#' @param ... Must be empty. Present so that every argument after it has
#'   to be named in full.
#' @param variance `r lifecycle::badge("experimental")` How the variance of
#'   the gaugings about the curve is modelled: `var_const()` (or `"const"`, the default), `var_prop()` (or
#'   `"prop"`), `var_power()` (or `"power"`), or `var_spec()` with the
#'   variances. See [variance].
#' @param offset The offset, \eqn{c} in the formula: `NULL` (the default) to
#'   estimate it, or a known value, below every gauged stage, to hold it
#'   fixed.
#' @param control Settings for [stats::nls()], as from [stats::nls.control()].
#' @return An `rc_powerlaw` object; see [rating_curve] for its contents.
#' @seealso [predict()][predict.rating_curve] for discharge at given stages,
#'   with confidence and prediction limits.
#' @examples
#' fit <- rc_powerlaw(discharge, stage, data = thompson)
#' predict(fit, new_stage = c(1, 3, 6), conflev = 0.95)
#'
#' # constant coefficient of variation instead of constant variance
#' fit_prop <- rc_powerlaw(discharge, stage, data = thompson, variance = "prop")
#' predict(fit_prop, new_stage = c(1, 3, 6), conflev = 0.95)
#'
#' # the offset known, say from a survey of the control
#' rc_powerlaw(discharge, stage, data = thompson, variance = "prop", offset = -1.3)
#' @export
rc_powerlaw <- function(
  discharge,
  stage,
  ...,
  data = NULL,
  variance = var_const(),
  offset = NULL,
  control = stats::nls.control(maxiter = 1000, tol = 1e-6)
) {
  ## error checks and warnings
  # discharge and stage may use columns of `data`, or be vectors
  rlang::check_dots_empty()
  checkmate::assert_data_frame(data, null.ok = TRUE)
  discharge <- rlang::eval_tidy(rlang::enquo(discharge), data)
  stage <- rlang::eval_tidy(rlang::enquo(stage), data)
  checkmate::assert_numeric(discharge, min.len = 1L)
  checkmate::assert_numeric(stage, len = length(discharge))
  checkmate::assert_number(offset, null.ok = TRUE, finite = TRUE)
  checkmate::assert_list(control, names = "named")
  # the weighting scheme; specified weights are kept aligned with the
  # gaugings that remain
  weighting <- resolve_variance(
    variance,
    keep = stats::complete.cases(discharge, stage),
    fitter = "rc_powerlaw",
    power_ok = TRUE
  )
  if (has_scatter(weighting)) {
    return(fit_with_scatter(
      rc_powerlaw,
      discharge,
      stage,
      variance = weighting,
      settings = list(offset = offset, control = control)
    ))
  }
  # as given, for refitting; `weighting` may gain an estimate below
  wts_given <- weighting
  wts_code <- weighting$type
  # the engine fits with weights, the reciprocals of the variances
  wts <- if (weighting$type == "spec") 1 / weighting$values

  ## remove missing observations
  qh <- drop_incomplete(discharge, stage)
  discharge <- qh$discharge
  stage <- qh$stage
  if (!is.null(offset) && offset >= min(stage)) {
    stop("`offset` must be below every gauged stage.", call. = FALSE)
  }

  ## the curve; a given offset enters it as a number, not a parameter
  formula <- if (is.null(offset)) {
    discharge ~ a * (stage - c)^b
  } else {
    eval(bquote(discharge ~ a * (stage - .(offset))^b))
  }

  ## generate starting values using lm on log-transformed data
  cstart <- if (is.null(offset)) {
    min(stage) - 0.1 * (max(stage) - min(stage))
  } else {
    offset
  }
  start_lm <- stats::lm(log(discharge) ~ log(stage - cstart))
  astart <- unname(exp(start_lm$coefficients[1]))
  bstart <- unname(start_lm$coefficients[2])
  start <- list(a = astart, b = bstart)
  if (is.null(offset)) {
    start$c <- cstart
  }
  irls <- NULL

  # use nls to determine optimal parameters - no weights or specified weights
  if (wts_code %in% c("const", "spec")) {
    if (wts_code == "const") {
      wts <- rep(1, length(discharge))
    }
    checkmate::assert_numeric(wts, len = length(discharge), .var.name = "wts")
    mod_nls <- stats::nls(
      formula,
      data = data.frame(discharge = discharge, stage = stage),
      weights = wts,
      start = start,
      control = control
    )
  } else {
    # proportional weights, by iterative reweighting from the log-log curve;
    # under var_power() this is the starting point for estimating the power
    rounds <- if (wts_code == "prop") weighting else var_prop()
    fit_fun <- function(wts, start) {
      stats::nls(
        formula,
        data = data.frame(discharge = discharge, stage = stage, wts = wts),
        weights = wts,
        start = start,
        control = control
      )
    }
    res <- reweight_in_rounds(
      fit_fun,
      yp = astart * (stage - cstart)^bstart,
      start = start,
      tol = rounds$tol,
      maxiter = rounds$maxiter
    )
    mod_nls <- res$model
    wts <- res$weights
    irls <- res$irls
    if (wts_code == "power") {
      # estimate the power with the curve, by generalised least squares
      mod_nls <- nlme::gnls(
        formula,
        data = data.frame(discharge = discharge, stage = stage),
        start = as.list(stats::coef(mod_nls)),
        weights = weighting$varfunc,
        control = nlme::gnlsControl(maxIter = 1e5, minScale = 1e-5)
      )
      weighting$exponent <- unname(stats::coef(
        mod_nls$modelStruct$varStruct,
        unconstrained = FALSE
      ))
      wts <- 1 / as.numeric(stats::fitted(mod_nls))^(2 * weighting$exponent)
      irls <- NULL
    }
  }
  mod_sum <- summary(mod_nls)
  coefs <- stats::coef(mod_nls)
  c <- if (is.null(offset)) coefs[["c"]] else offset

  qh <- tibble::as_tibble(qh)
  outlist <- list(
    gaugings = qh,
    curve_parameters = list(a = coefs[["a"]], b = coefs[["b"]], c = c),
    settings = list(variance = wts_given, offset = offset, control = control),
    weights_used = wts,
    irls = irls,
    variance = weighting,
    rse = mod_sum$sigma,
    model = mod_nls
  )
  structure(outlist, class = c("rc_powerlaw", "rating_curve"))
}


#' Predict discharge from a rating curve
#'
#' Evaluates a fitted rating curve at the stages given and, optionally,
#' adds confidence limits, prediction limits and the prediction standard
#' deviation. It works the same way for every kind of fit: call
#' `predict(fit, ...)`, and R picks the method for the fit's class.
#'
#' @section Choosing a method:
#' The default, `"delta"`, gives the fit's own analytic limits. For the
#' power laws it approximates the curve by a straight line in its
#' parameters about the estimates. It is fast, and good with plenty of
#' gaugings.
#'
#' For a two-segment curve the delta method **is not reliable near the
#' breakpoint**. The curve has a corner at `stage = k`, so the
#' approximation switches form there and the limits jump: on one fitted
#' curve the band widened from 29 to 242 m^3 s^-1 across the breakpoint. In
#' a simulation study a nominal 95% delta interval covered the true curve
#' only about two-thirds of the time just above the breakpoint, against
#' roughly 97% for `"boot"`. Away from the breakpoint it behaves normally.
#' So use `"delta"` for a quick look or where the breakpoint is not of
#' interest, and `"boot"` where the limits there matter.
#'
#' (A third approach, drawing parameter vectors from their asymptotic
#' normal distribution and pushing each draw through the model, was tried
#' for two-segment curves and dropped. When a segment is poorly identified,
#' as the lower segment at Sauze is, the draws too often land on impossible
#' curves, and the limits are meaningless.)
#'
#' @section The bootstrap:
#' `method = "boot"` resamples the gaugings with replacement, refits the
#' curve to each resample with the arguments the fit was made with, and
#' summarises the spread of the refitted curves. For a two-segment curve
#' each refit repeats the search over starting breakpoints. Under
#' [var_spec()] the variances are resampled along with the gaugings. A
#' resample fails if its fit errors or its reweighting does not converge;
#' failed resamples are redrawn, up to `B * max_tries_factor` attempts in
#' all. The number of resamples that fitted is recorded in
#' `attr(, "B_success")`.
#'
#' Confidence limits are the pointwise percentiles of the refitted curves,
#' so they need no straight-line approximation of the curve and no
#' assumption that the scatter is normal. Prediction limits, and `pred_sd`,
#' add the scatter of a new gauging, from the fit's variance scheme and
#' residual standard error, to the spread of the refitted curves, and use
#' the t distribution on the fit's residual degrees of freedom, on the
#' scale the model is fitted on. They still assume normal scatter, and are
#' `NA` where the delta method's are.
#'
#' The bootstrap costs a refit for each resample, and with few gaugings the
#' resamples are a coarse picture of the sampling variation, so its limits
#' are not automatically the better ones. Under [var_power()] each refit
#' estimates the power again, which is slow. For [rc_loess()] with
#' `extrapolate = FALSE`, a resample has no curve beyond its own gaugings,
#' so limits near the ends of the gauged range rest on fewer resamples.
#'
#' @section What the limits assume:
#' Prediction limits, from either method, use the t distribution, so they
#' assume the scatter of the gaugings about the curve is normal (on the log
#' scale, for [rc_powerlaw_log()]), with the spread the variance scheme
#' describes. If the scatter is skewed or has heavy tails, they can miss,
#' especially at high levels such as 0.99. Check the residuals before
#' relying on them. Delta-method confidence limits depend on this only
#' mildly, because estimates average over many gaugings; bootstrap
#' confidence limits do not depend on it.
#'
#' Even when the scatter is normal, most delta-method limits are
#' approximations: a 95% interval covers the truth roughly, not exactly,
#' 95% of the time. That is because the curve is nonlinear in its
#' parameters and is approximated by a straight line about the estimates,
#' because the weights are themselves estimated from the fit (under
#' [var_prop()] and [var_power()]), or, for [rc_loess()], because of the
#' smoother's approximations. The approximation is good with plenty of
#' gaugings, and poorer with few, beyond the range of the gaugings, or
#' near the breakpoint of a two-segment curve. The limits are exact only
#' for fits that are linear in their parameters with weights fixed in
#' advance: [rc_poly()] with [var_const()] or [var_spec()], and
#' [rc_powerlaw_log()] with `offset` given.
#'
#' @section Where there are no prediction limits:
#' Two kinds of fit say nothing about how a new gauging scatters, so their
#' prediction limits and `pred_sd` are `NA`, with a note: fits with
#' [var_spec()] alone, whose variances belong to the fitted gaugings, and
#' [rc_loess()], for which prediction limits are not implemented. Adding
#' scatter to estimate, as in `var_spec(values) + var_prop()`, gives
#' prediction limits to both; see [variance].
#'
#' @section Bayesian fits:
#' For [rc_powerlaw_bayes()] and [rc_powerlaw2_bayes()] the columns are
#' the same, and come from the posterior draws kept on the fit. `fit` is
#' the curve at the posterior mode. `ci_lwr` and `ci_upr` are a credible
#' interval for the curve: the percentiles, at each stage, of the curves
#' the draws give. `pi_lwr` and `pi_upr` are percentiles of the posterior
#' predictive distribution of a gauging, which adds the scatter each draw
#' estimates to its curve, and `pred_sd` is that distribution's standard
#' deviation. As with a sum of variance schemes, the scatter of a new
#' gauging leaves out measurement error. There is no `method` to choose,
#' and no straight-line approximation or t distribution behind the limits;
#' they are as good as the draws, of which there are 500 by default.
#'
#' @param object A fit from [rc_powerlaw()], [rc_powerlaw_log()],
#'   [rc_poly()], [rc_loess()], [rc_powerlaw2()], [rc_powerlaw_bayes()]
#'   or [rc_powerlaw2_bayes()].
#' @param ... For `method = "boot"`, its settings:
#'   \describe{
#'     \item{`B`}{The number of resamples that must fit successfully
#'       (default 1000).}
#'     \item{`max_tries_factor`}{A cap on the attempts, `B *
#'       max_tries_factor` (default 3), so that the bootstrap ends even if
#'       many resamples fail.}
#'   }
#'   For `method = "delta"`, must be empty. Any other argument is an error,
#'   not silently ignored.
#' @param new_stage Stages at which to predict discharge. If `NULL`, a grid
#'   of 1000 equally spaced stages spanning the gauged range is used. A
#'   stage that is `NA` gives a row of `NA`s, so there is a row for each
#'   stage given.
#' @param conflev The level of the confidence limits, which are for the
#'   curve; if `NULL`, none are returned.
#' @param predlev The level of the prediction limits, which are for a new
#'   gauging; if `NULL`, none are returned.
#' @param pred_sd If `TRUE`, add the prediction standard deviation as a
#'   column, `pred_sd`: the standard deviation of a new gauging about the
#'   fitted curve at each stage, which the prediction limits are built from.
#'   It combines the uncertainty of the curve with the scatter of a gauging,
#'   so it is not the standard error of the fitted curve. It is in the
#'   units of discharge: for [rc_powerlaw_log()], which takes a new gauging
#'   to be lognormal about the curve, it is the standard deviation of that
#'   lognormal distribution. With `method = "boot"`, the curve's part is
#'   the spread of the refitted curves.
#' @param method For least-squares fits, how the limits are computed:
#'   `"delta"` (the default), the
#'   fit's own analytic limits, or `"boot"`, a bootstrap. See "Choosing a
#'   method" and "The bootstrap".
#' @return A tibble with the stages (`stage`), the predicted discharges
#'   (`fit`) and, if requested, the lower and upper confidence limits
#'   (`ci_lwr`, `ci_upr`), prediction limits (`pi_lwr`, `pi_upr`) and
#'   prediction standard deviation (`pred_sd`). Which columns are present
#'   depends only on what was asked for, never on the kind of fit, the
#'   variance scheme or the method, so results from different fits stack.
#'   A quantity that cannot be computed is `NA`.
#' @seealso [rating_table()] for a table of stage and discharge, and
#'   [plot.rating_curve()] to draw the curve with its limits.
#' @examples
#' fit <- rc_powerlaw(discharge, stage, data = thompson, variance = "prop")
#'
#' # the curve alone
#' predict(fit, new_stage = c(1, 3, 6))
#'
#' # with 95% confidence and prediction limits
#' predict(fit, new_stage = c(1, 3, 6), conflev = 0.95, predlev = 0.95)
#'
#' # the prediction standard deviation
#' predict(fit, new_stage = c(1, 3, 6), pred_sd = TRUE)
#'
#' # bootstrap limits; B is small here to keep the example quick
#' set.seed(1)
#' predict(
#'   fit,
#'   new_stage = c(1, 3, 6),
#'   conflev = 0.95,
#'   method = "boot",
#'   B = 50
#' )
#'
#' # the same call works for every kind of fit
#' fit_log <- rc_powerlaw_log(discharge, stage, data = thompson)
#' predict(fit_log, new_stage = c(1, 3, 6), conflev = 0.95)
#'
#' fit_poly <- rc_poly(discharge, stage, data = thompson, degree = 3)
#' predict(fit_poly, new_stage = c(1, 3, 6), conflev = 0.95)
#'
#' # loess has confidence limits only
#' fit_loess <- rc_loess(discharge, stage, data = thompson)
#' predict(fit_loess, new_stage = c(1, 3, 6), conflev = 0.95)
#'
#' # the columns never depend on the fit, so results stack
#' rbind(
#'   predict(fit, new_stage = 3, conflev = 0.95),
#'   predict(fit_loess, new_stage = 3, conflev = 0.95)
#' )
#'
#' # A two-segment curve: compare the two methods either side of the
#' # breakpoint, at about 1.85 m. The delta band jumps there, and the
#' # bootstrap band does not.
#' if (requireNamespace("RBaM", quietly = TRUE)) {
#'   sauze <- sauze()
#'   fit2 <- rc_powerlaw2(discharge, stage, data = sauze, kstart = 1)
#'   hp <- c(1, 1.5, 2, 4)
#'   predict(fit2, new_stage = hp, conflev = 0.95)
#'   predict(fit2, new_stage = hp, conflev = 0.95, method = "boot", B = 50)
#' }
#' @name predict.rating_curve
#' @aliases predict.rating_curve
#' @rdname predict.rating_curve
#' @export
predict.rc_powerlaw <- function(
  object,
  ...,
  new_stage = NULL,
  conflev = NULL,
  predlev = NULL,
  pred_sd = FALSE,
  method = c("delta", "boot")
) {
  method <- rlang::arg_match(method)
  checkmate::assert_flag(pred_sd)
  checkmate::assert_number(conflev, null.ok = TRUE, lower = 0, upper = 1)
  checkmate::assert_number(predlev, null.ok = TRUE, lower = 0, upper = 1)
  if (anyNA(new_stage)) {
    return(predict_at_present(
      new_stage,
      conflev,
      predlev,
      pred_sd = pred_sd,
      compute = function(stage) {
        stats::predict(
          object,
          new_stage = stage,
          conflev = conflev,
          predlev = predlev,
          pred_sd = pred_sd,
          method = method,
          ...
        )
      }
    ))
  }
  if (method == "boot") {
    return(boot_limits(
      object,
      new_stage = new_stage,
      conflev = conflev,
      predlev = predlev,
      pred_sd = pred_sd,
      ...
    ))
  }
  if (has_scatter(object$settings$variance)) {
    rlang::check_dots_empty()
    return(scatter_limits(object, new_stage, conflev, predlev, pred_sd))
  }
  rlang::check_dots_empty()
  predlim <- !is.null(predlev)
  conflim <- !is.null(conflev)
  wts_code <- object$settings$variance$type
  if (predlim && wts_code == "spec") {
    message("Note: prediction limits cannot be computed for specified weights")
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
  if (inherits(mod, "gnls")) {
    # the power was estimated, by nlme::gnls()
    out_df <- gnls_limits(
      mod,
      stage_df,
      object$curve_parameters,
      object$variance$exponent,
      conflev,
      predlev
    )
    if (pred_sd) {
      out_df <- add_pred_sd(out_df, object)
    }
    return(out_df)
  }
  yvec <- unname(stats::predict(mod, newdata = stage_df))
  out_df <- data.frame(stage = stage, fit = yvec)
  if (conflim) {
    if (wts_code == "const" || wts_code == "spec") {
      ci_mat <- investr::predFit(
        mod,
        newdata = stage_df,
        interval = "confidence",
        level = conflev
      )
    } else {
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
  # Under "spec" weights the observation variances are supplied rather than
  # estimated, so a new observation's scatter is not identified. Return the
  # columns as NA rather than dropping them, so that the set of columns
  # depends only on what was asked for (Dan, 2026-08-03; Paul agreed).
  if (predlim && wts_code == "spec") {
    out_df$pi_lwr <- NA_real_
    out_df$pi_upr <- NA_real_
  }
  if (predlim && wts_code != "spec") {
    if (wts_code == "const") {
      pi_mat <- investr::predFit(
        mod,
        newdata = stage_df,
        interval = "prediction",
        level = predlev
      )
    } else {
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
  if (pred_sd) {
    out_df <- add_pred_sd(out_df, object)
  }
  out_df
}


#' Limits for a power law fitted with the power of its scatter estimated
#'
#' Delta-method limits for a power law fitted by [nlme::gnls()] with the
#' scatter proportional to a power of the fitted flow. The curve's standard
#' error is `sqrt(g' V g)`, where `g` is the gradient of `a (h - c)^b` in its
#' estimated parameters (`c` may be fixed) and `V` their covariance matrix. A new gauging adds its scatter,
#' `sigma^2 fit^(2 power)`. The estimated power is treated as known, and the
#' limits use the t distribution on the fit's residual degrees of freedom.
#'
#' @param mod An [nlme::gnls()] fit of `a * (stage - c)^b`.
#' @param stage_df Data frame of stages, with column `stage`.
#' @param pars The curve's parameters, `a`, `b` and `c`.
#' @param power The estimated power of the scatter.
#' @param conflev,predlev Levels, or `NULL` to omit those limits.
#' @return A tibble of predictions and limits.
#' @noRd
gnls_limits <- function(mod, stage_df, pars, power, conflev, predlev) {
  a <- pars[["a"]]
  b <- pars[["b"]]
  c <- pars[["c"]]
  depth <- stage_df$stage - c
  fit <- a * depth^b
  gradient <- cbind(
    a = depth^b,
    b = fit * log(depth),
    c = -a * b * depth^(b - 1)
  )
  estimated <- names(stats::coef(mod))
  gradient <- gradient[, estimated, drop = FALSE]
  vcov_mat <- stats::vcov(mod)[estimated, estimated, drop = FALSE]
  se_fit <- sqrt(rowSums((gradient %*% vcov_mat) * gradient))
  df <- mod$dims$N - mod$dims$p
  out_df <- data.frame(stage = stage_df$stage, fit = fit)
  if (!is.null(conflev)) {
    margin <- stats::qt((1 + conflev) / 2, df) * se_fit
    out_df$ci_lwr <- fit - margin
    out_df$ci_upr <- fit + margin
  }
  if (!is.null(predlev)) {
    se_new <- sqrt(se_fit^2 + mod$sigma^2 * fit^(2 * power))
    margin <- stats::qt((1 + predlev) / 2, df) * se_new
    out_df$pi_lwr <- fit - margin
    out_df$pi_upr <- fit + margin
  }
  tibble::as_tibble(out_df)
}
