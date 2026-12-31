# Bootstrap interval method, for every kind of fit.

#' Bootstrap limits for a rating curve
#'
#' The `method_boot()` limits of `predict()`; the method is documented in
#' [predict.rating_curve()] and its settings in [method_boot()]. Each
#' resample is refitted with the arguments recorded in `object$settings`,
#' so the resamples reproduce the original call by construction.
#'
#' @param object A least-squares fit.
#' @param new_stage The stages, or `NULL` for the fit's own grid. None is
#'   missing: `predict_rows()` deals with those first.
#' @param conflev,predlev Levels, or `NULL` to leave those limits out.
#' @param pred_sd Whether to add the `pred_sd` column.
#' @param settings The bootstrap's settings, from [method_boot()].
#' @return A tibble, with attribute `"B_success"`.
#' @noRd
boot_limits <- function(
  object,
  new_stage = NULL,
  conflev = NULL,
  predlev = NULL,
  pred_sd = FALSE,
  settings = method_boot()
) {
  stage <- if (is.null(new_stage)) stage_grid(object) else new_stage
  gaugings <- object$gaugings
  n <- nrow(gaugings)
  parametric <- settings$type == "parametric"
  on_log <- inherits(object, "rc_powerlaw_log")

  # -- What each resample is refitted with: the function and the arguments
  # the fit was made with. Anything else would bootstrap a different model
  # from the one being reported on. The fitting functions are named after
  # their classes.
  fitter <- match.fun(class(object)[1])
  fit_args <- object$settings
  # the gaugings' measurement variances, which are resampled along with
  # them
  has_known <- identical(fit_args$variance$type, "sum")
  known <- if (has_known) fit_args$variance$values
  if (has_known && length(known) != n) {
    stop(
      "The bootstrap needs the `measurement_sd` of each gauging the fit ",
      "kept.",
      call. = FALSE
    )
  }
  if (parametric) {
    # what the fit gives each gauging: the curve at its stage, and its
    # standard deviation about it
    mu <- as.numeric(stats::fitted(object))
    sd <- residual_sd(object)
    if (length(sd) != n || anyNA(sd)) {
      stop(
        "This fit does not give each gauging a standard deviation to draw ",
        "discharges with. Use `method_boot(type = \"cases\")`.",
        call. = FALSE
      )
    }
    # a power law gives no flow below zero, and nor does a gauging
    positive <- !inherits(object, c("rc_poly", "rc_loess"))
  }
  curve_at <- function(fit) {
    as.numeric(stats::predict(fit, new_stage = stage)$fit)
  }
  # a loess fit that does not extrapolate has no curve beyond its gaugings,
  # and a resample can span less than the gaugings do
  na_ok <- inherits(object, "rc_loess") && !isTRUE(fit_args$extrapolate)

  # -- The resamples: the curve of each refit, a row for each. A resample
  # that fails is drawn again, up to a limit.
  B <- settings$B
  curves <- matrix(NA_real_, nrow = B, ncol = length(stage))
  n_fitted <- 0L
  tries <- 0L
  max_tries <- B * settings$max_tries_factor
  if (isTRUE(settings$progress)) {
    bar <- utils::txtProgressBar(max = B, style = 3, file = stderr())
    on.exit(close(bar), add = TRUE)
  }
  while (n_fitted < B && tries < max_tries) {
    tries <- tries + 1L
    args <- fit_args
    if (parametric) {
      rows <- seq_len(n)
      discharge <- draw_discharge(mu, sd, on_log = on_log, positive = positive)
    } else {
      rows <- sample.int(n, n, replace = TRUE)
      discharge <- gaugings$discharge[rows]
      if (has_known) {
        args$variance$values <- known[rows]
      }
    }
    resample <- list(discharge = discharge, stage = gaugings$stage[rows])
    # a resample whose reweighting does not converge counts as a failure,
    # like one whose fit errors, rather than warning once per resample
    curve <- tryCatch(
      suppressWarnings({
        refit <- do.call(fitter, c(resample, args))
        if (isFALSE(refit$irls$converged)) NULL else curve_at(refit)
      }),
      error = function(e) NULL
    )
    if (is.null(curve) || any(!is.finite(curve) & !(na_ok & is.na(curve)))) {
      next
    }
    n_fitted <- n_fitted + 1L
    curves[n_fitted, ] <- curve
    if (isTRUE(settings$progress)) {
      utils::setTxtProgressBar(bar, n_fitted)
    }
  }
  if (n_fitted < B) {
    warning(
      sprintf(
        paste(
          "The bootstrap stopped after %d attempts with %d of the %d",
          "resamples fitted, so its limits rest on those %d. Fits that",
          "fail this often say the curve asks too much of the gaugings;",
          "`max_tries_factor` in `method_boot()` allows more attempts."
        ),
        tries,
        n_fitted,
        B,
        n_fitted
      ),
      call. = FALSE
    )
    curves <- curves[seq_len(n_fitted), , drop = FALSE]
  }

  # -- The limits.
  fit <- curve_at(object)
  out <- tibble::tibble(stage = stage, fit = fit)
  # Confidence limits: percentiles of the refitted curves.
  if (!is.null(conflev)) {
    tail <- (1 - conflev) / 2
    limits <- apply(
      curves,
      2,
      stats::quantile,
      probs = c(tail, 1 - tail),
      names = FALSE,
      na.rm = TRUE
    )
    out$ci_lwr <- limits[1, ]
    out$ci_upr <- limits[2, ]
  }
  # Prediction limits: the spread of the refitted curves at each stage and
  # the scatter of a gauging, added as variances, with a t quantile on the
  # fit's residual degrees of freedom, all on the scale the model is fitted
  # on. (Resampling a residual for each stage instead gives jagged limits,
  # because the pool of residuals is small.)
  if (!is.null(predlev) || pred_sd) {
    to_scale <- if (on_log) log else identity
    from_scale <- if (on_log) exp else identity
    # on the log scale, a resample with no flow at a stage is -Inf there
    se <- apply(to_scale(curves), 2, function(x) stats::sd(x[is.finite(x)]))
    sd_new <- sqrt(se^2 + scatter_sd(object, fit)^2)
    if (on_log) {
      # no flow, so no scatter in proportion to it
      sd_new[fit == 0] <- 0
    }
    if (!is.null(predlev)) {
      half <- stats::qt((1 + predlev) / 2, df = residual_df(object)) * sd_new
      out$pi_lwr <- from_scale(to_scale(fit) - half)
      out$pi_upr <- from_scale(to_scale(fit) + half)
    }
    if (pred_sd) {
      out$pred_sd <- sd_of_discharge(object, fit, sd_new)
    }
  }
  attr(out, "B_success") <- n_fitted
  out
}


# Discharges for a parametric resample: normal about the curve `mu` with
# standard deviations `sd`, or lognormal for a fit on the log scale, where
# `sd` is of the log. With `positive`, the normal is cut off at zero, which
# is the same as drawing again whatever falls below it; `mu` is then never
# below zero, so at least half of the normal is left.
draw_discharge <- function(mu, sd, on_log, positive) {
  if (on_log) {
    return(mu * exp(stats::rnorm(length(mu), sd = sd)))
  }
  if (!positive) {
    return(stats::rnorm(length(mu), mu, sd))
  }
  below <- stats::pnorm(0, mu, sd)
  q <- stats::qnorm(stats::runif(length(mu), below, 1), mu, sd)
  # no scatter (a gauging of no flow, taken as exact) leaves the curve
  ifelse(sd == 0, mu, pmax(q, 0))
}
