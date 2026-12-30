# Bootstrap interval method, for every kind of fit.

#' Bootstrap limits for a rating curve
#'
#' The `method_boot()` back end of the `predict()` methods; the method is
#' documented in [predict.rc_powerlaw()] and its settings in
#' [method_boot()]. Each resample is refitted with the arguments recorded
#' in `object$settings`, so the resamples reproduce the original call by
#' construction.
#'
#' @param object A `rating_curve` fit.
#' @param new_stage,conflev,predlev As in [predict.rc_powerlaw()].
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
  checkmate::assert_class(object, "rating_curve")
  stage <- if (is.null(new_stage)) stage_grid(object) else new_stage
  # NA stages never reach here: predict_rows() deals with them first
  checkmate::assert_numeric(
    stage,
    min.len = 1L,
    finite = TRUE,
    any.missing = FALSE
  )
  B <- settings$B
  parametric <- settings$type == "parametric"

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
  # the gaugings' measurement variances are resampled along with them
  given <- wts_code == "sum"
  wts_full <- if (given) fit_args$variance$values
  if (given && (is.null(wts_full) || length(wts_full) != n)) {
    stop(
      "The bootstrap needs the `measurement_sd` of each gauging the fit ",
      "kept.",
      call. = FALSE
    )
  }
  curve_at <- function(fit) {
    as.numeric(stats::predict(fit, new_stage = stage)$fit)
  }
  fit_grid <- curve_at(object)
  on_log <- inherits(object, "rc_powerlaw_log")
  # a loess fit that does not extrapolate has no curve beyond its gaugings,
  # and a resample can span less than the gaugings do
  na_ok <- inherits(object, "rc_loess") && !isTRUE(fit_args$extrapolate)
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

  # Resampling loop. Skip (and retry) resamples that fail to converge.
  boot_mat <- matrix(NA_real_, nrow = B, ncol = length(stage))
  nb <- 0L
  tries <- 0L
  max_tries <- B * settings$max_tries_factor
  if (isTRUE(settings$progress)) {
    bar <- utils::txtProgressBar(max = B, style = 3, file = stderr())
    on.exit(close(bar), add = TRUE)
  }
  while (nb < B && tries < max_tries) {
    tries <- tries + 1L
    args_b <- fit_args
    if (parametric) {
      s <- seq_len(n)
      qb <- draw_discharge(mu, sd, on_log = on_log, positive = positive)
    } else {
      s <- sample.int(n, n, replace = TRUE)
      qb <- qc[s]
      if (given) {
        args_b$variance$values <- wts_full[s]
      }
    }
    # a resample whose reweighting does not converge counts as a failure,
    # like one whose fit errors, rather than warning once per resample
    yb <- tryCatch(
      suppressWarnings({
        fb <- do.call(fitter, c(list(discharge = qb, stage = hc[s]), args_b))
        if (isFALSE(fb$irls$converged)) NULL else curve_at(fb)
      }),
      error = function(e) NULL
    )
    if (is.null(yb) || any(!is.finite(yb) & !(na_ok & is.na(yb)))) {
      next
    }
    nb <- nb + 1L
    boot_mat[nb, ] <- yb
    if (isTRUE(settings$progress)) {
      utils::setTxtProgressBar(bar, nb)
    }
  }
  if (nb < B) {
    warning(
      sprintf(
        paste(
          "The bootstrap stopped after %d attempts with %d of the %d",
          "resamples fitted, so its limits rest on those %d. Fits that",
          "fail this often say the curve asks too much of the gaugings;",
          "`max_tries_factor` in `method_boot()` allows more attempts."
        ),
        tries,
        nb,
        B,
        nb
      ),
      call. = FALSE
    )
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
    to_scale <- if (on_log) log else identity
    from_scale <- if (on_log) exp else identity
    # on the log scale, a resample with no flow at a stage is -Inf there
    se_boot <- apply(to_scale(boot_mat), 2, function(x) {
      stats::sd(x[is.finite(x)])
    })
    sd_new <- sqrt(se_boot^2 + scatter_sd(object, fit_grid)^2)
    if (on_log) {
      # no flow, so no scatter in proportion to it
      sd_new[fit_grid == 0] <- 0
    }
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


# The standard deviation of a new gauging about the curve, where the curve
# is `fit`, on the scale the model is fitted on: the fit's variance scheme
# and its residual standard error. NA under variances that were given,
# which say nothing of a new gauging.
scatter_sd <- function(object, fit) {
  if (inherits(object, "rc_powerlaw_log")) {
    return(rep(object$rse, length(fit)))
  }
  if (has_scatter(object$settings$variance)) {
    return(scatter_at(object$variance$scatter_sd, fit))
  }
  power <- switch(
    object$settings$variance$type,
    const = 0,
    prop = 1,
    power = object$variance$exponent,
    NA_real_
  )
  object$rse * abs(fit)^power
}
