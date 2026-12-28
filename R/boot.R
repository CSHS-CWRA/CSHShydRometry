# Bootstrap interval method, for every kind of fit.

#' Bootstrap limits for a rating curve
#'
#' The `method = "boot"` back end of the `predict()` methods; the method and
#' its arguments are documented in [predict.rc_powerlaw()]. Each resample of
#' the gaugings is refitted with the arguments recorded in `object$settings`,
#' so the resamples reproduce the original call by construction.
#'
#' @param object A `rating_curve` fit.
#' @param ... Must be empty.
#' @param new_stage,conflev,predlev,pred_sd,B,max_tries_factor As in
#'   [predict.rc_powerlaw()].
#' @return A tibble, with attribute `"B_success"`.
#' @noRd
boot_limits <- function(
  object,
  ...,
  new_stage = NULL,
  conflev = NULL,
  predlev = NULL,
  pred_sd = FALSE,
  B = 1000,
  max_tries_factor = 3
) {
  checkmate::assert_class(object, "rating_curve")
  stage <- if (is.null(new_stage)) stage_grid(object) else new_stage
  # NA stages never reach here: the predict() methods hand them to
  # predict_at_present() first; Inf is an error
  checkmate::assert_numeric(
    stage,
    min.len = 1L,
    finite = TRUE,
    any.missing = FALSE
  )
  checkmate::assert_number(conflev, null.ok = TRUE, lower = 0, upper = 1)
  checkmate::assert_number(predlev, null.ok = TRUE, lower = 0, upper = 1)
  checkmate::assert_count(B, positive = TRUE)
  checkmate::assert_number(max_tries_factor, lower = 1)
  rlang::check_dots_empty()

  # The function and the arguments the fit was made with. Refitting with
  # anything else would bootstrap a different model from the one being
  # reported on. The fitting functions are named after their classes.
  fitter <- match.fun(class(object)[1])
  fit_args <- object$settings
  # rc_powerlaw_log() has no variance scheme
  wts_code <- if (is.null(fit_args$variance)) "const" else fit_args$variance$type

  qh <- object$gaugings
  qc <- qh$discharge
  hc <- qh$stage
  n <- length(hc)
  # variances given for the gaugings, alone or in a sum, are resampled
  # along with them
  given <- wts_code %in% c("spec", "sum")
  wts_full <- if (given) fit_args$variance$values
  if (given && (is.null(wts_full) || length(wts_full) != n)) {
    stop(
      "The bootstrap needs the variances given to `var_spec()`, one for each ",
      "gauging the fit kept.",
      call. = FALSE
    )
  }
  curve_at <- function(fit) {
    as.numeric(stats::predict(fit, new_stage = stage)$fit)
  }
  fit_grid <- curve_at(object)
  # a loess fit that does not extrapolate has no curve beyond its gaugings,
  # and a resample can span less than the gaugings do
  na_ok <- inherits(object, "rc_loess") && !isTRUE(fit_args$extrapolate)

  # Case-resampling loop. Skip (and retry) resamples that fail to converge.
  boot_mat <- matrix(NA_real_, nrow = B, ncol = length(stage))
  nb <- 0L
  tries <- 0L
  max_tries <- B * max_tries_factor
  while (nb < B && tries < max_tries) {
    tries <- tries + 1L
    s <- sample.int(n, n, replace = TRUE)
    args_b <- fit_args
    if (given) {
      args_b$variance$values <- wts_full[s]
    }
    # a resample whose reweighting does not converge counts as a failure,
    # like one whose fit errors, rather than warning once per resample
    yb <- tryCatch(
      suppressWarnings({
        fb <- do.call(fitter, c(list(discharge = qc[s], stage = hc[s]), args_b))
        if (isFALSE(fb$irls$converged)) NULL else curve_at(fb)
      }),
      error = function(e) NULL
    )
    if (is.null(yb) || any(!is.finite(yb) & !(na_ok & is.na(yb)))) {
      next
    }
    nb <- nb + 1L
    boot_mat[nb, ] <- yb
  }
  if (nb < B) {
    warning(sprintf(
      "Bootstrap: only %d of %d resamples converged.",
      nb,
      B
    ))
    boot_mat <- boot_mat[seq_len(nb), , drop = FALSE]
  }

  out <- data.frame(stage = stage, fit = fit_grid)

  # Confidence limits: percentiles of the refitted curves.
  if (!is.null(conflev)) {
    a <- (1 - conflev) / 2
    ci <- t(apply(
      boot_mat,
      2,
      stats::quantile,
      probs = c(a, 1 - a),
      names = FALSE,
      na.rm = TRUE
    ))
    out$ci_lwr <- ci[, 1]
    out$ci_upr <- ci[, 2]
  }

  # Prediction limits: the spread of the refitted curves at each stage and
  # the scatter of a gauging, added as variances, with a t quantile on the
  # fit's residual degrees of freedom, all on the scale the model is fitted
  # on. (Resampling a residual for each stage instead gives jagged limits,
  # because the pool of residuals is small.)
  if (!is.null(predlev) || pred_sd) {
    on_log <- inherits(object, "rc_powerlaw_log")
    to_scale <- if (on_log) log else identity
    from_scale <- if (on_log) exp else identity
    se_boot <- apply(to_scale(boot_mat), 2, stats::sd, na.rm = TRUE)
    sd_new <- sqrt(se_boot^2 + scatter_sd(object, fit_grid)^2)
    if (!is.null(predlev)) {
      tq <- stats::qt(1 - (1 - predlev) / 2, df = residual_df(object))
      out$pi_lwr <- from_scale(to_scale(fit_grid) - tq * sd_new)
      out$pi_upr <- from_scale(to_scale(fit_grid) + tq * sd_new)
    }
    if (pred_sd) {
      out$pred_sd <- sd_of_discharge(object, fit_grid, sd_new)
    }
  }

  attr(out, "B_success") <- nb
  out <- tibble::as_tibble(out)
  out
}


# The standard deviation of a new gauging about the curve, where the curve
# is `fit`, on the scale the model is fitted on: the fit's variance scheme
# and its residual standard error. NA where the fit says nothing of a new
# gauging: specified variances, which belong to the fitted gaugings, and
# loess, which has no prediction limits.
scatter_sd <- function(object, fit) {
  if (inherits(object, "rc_powerlaw_log")) {
    return(rep(object$rse, length(fit)))
  }
  if (has_scatter(object$settings$variance)) {
    return(scatter_at(object$variance$scatter_sd, fit))
  }
  if (inherits(object, "rc_loess")) {
    return(rep(NA_real_, length(fit)))
  }
  power <- switch(
    object$settings$variance$type,
    const = 0,
    prop = 1,
    power = object$variance$exponent,
    spec = NA_real_
  )
  object$rse * abs(fit)^power
}
