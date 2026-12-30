# Variance schemes whose scatter is estimated alongside known variances:
# var_linear(), and any scheme where the gaugings have a `measurement_sd`.

#' @rdname variance
#' @export
var_linear <- function(tol = 1e-6, maxiter = 50) {
  checkmate::assert_number(tol, lower = 0)
  checkmate::assert_count(maxiter, positive = TRUE)
  new_variance("linear", tol = tol, maxiter = maxiter)
}


# Whether a scheme has scatter to estimate beside variances that are known,
# so that one weighted fit cannot fit it.
has_scatter <- function(variance) {
  isTRUE(variance$type %in% c("sum", "linear"))
}


# The shape of the estimated scatter: "const", "prop" or "linear".
scatter_shape <- function(variance) {
  if (variance$type == "sum") variance$scatter else variance$type
}


# The standard deviation of the estimated scatter where the curve is `fit`:
# g1 + g2 * fit, of which "const" has only g1 and "prop" only g2.
scatter_at <- function(g, fit) {
  g[["g1"]] + g[["g2"]] * abs(fit)
}


#' Estimate the scatter about a curve taken as known
#'
#' Maximises the normal likelihood of the residuals over the scatter's
#' parameters, with each gauging's variance its known part plus the
#' scatter's. The squared residuals are scaled up by `n / df`, so that with
#' constant scatter and no known part the estimate is the usual residual
#' standard error, not the smaller maximum-likelihood one.
#'
#' @param residual,mu Residuals and fitted discharges.
#' @param known The known variances, or 0.
#' @param shape `"const"`, `"prop"` or `"linear"`.
#' @param df Residual degrees of freedom of the curve.
#' @return `c(g1 = , g2 = )`.
#' @noRd
estimate_scatter <- function(residual, mu, known, shape, df) {
  # a gauging of no flow where the curve gives none tells nothing of the
  # scatter, and would drive it to nothing at no flow
  told <- !(mu == 0 & residual == 0)
  residual <- residual[told]
  mu <- abs(mu[told])
  known <- if (length(known) > 1) known[told] else known
  n <- length(residual)
  r2 <- residual^2 * n / max(df, 1)
  # a floor keeps the likelihood finite where nothing is known and the
  # scatter is tried at zero
  floor_v <- 1e-12 * max(mean(r2), .Machine$double.xmin)
  loss <- function(g) {
    v <- pmax(known + (g[1] + g[2] * mu)^2, floor_v)
    sum(log(v) + r2 / v)
  }
  top_const <- 10 * sqrt(mean(r2)) + sqrt(floor_v)
  top_prop <- 10 * sqrt(mean((r2 / mu^2)[mu > 0])) + sqrt(floor_v)
  if (shape == "const") {
    g <- c(stats::optimize(function(x) loss(c(x, 0)), c(0, top_const))$minimum, 0)
  } else if (shape == "prop") {
    g <- c(0, stats::optimize(function(x) loss(c(0, x)), c(0, top_prop))$minimum)
  } else {
    # two parameters, and a surface that can have a ridge: start from all
    # of the scatter being constant, all proportional, and half of each
    starts <- list(
      c(top_const / 10, 0),
      c(0, top_prop / 10),
      c(top_const, top_prop) / 20
    )
    tries <- lapply(starts, function(s) {
      stats::optim(
        s,
        loss,
        method = "L-BFGS-B",
        lower = c(0, 0),
        control = list(parscale = c(top_const, top_prop) / 10)
      )
    })
    g <- tries[[which.min(vapply(tries, `[[`, numeric(1), "value"))]]$par
  }
  stats::setNames(g, c("g1", "g2"))
}


#' Fit a curve with scatter estimated beside known variances
#'
#' The fit behind `var_linear()`, and behind any scheme where the gaugings
#' have a `measurement_sd`. Each gauging's
#' variance is its known part plus the scatter's, and the scatter's
#' parameters are not known, so the weights are not either. The fit goes in
#' rounds: fit the curve with the current variances, by the fitting
#' function's own weighted fit; estimate the scatter from the residuals
#' (`estimate_scatter()`); recompute the variances; repeat until the fitted
#' discharges settle. This is the pseudo-likelihood method of Carroll and
#' Ruppert (1988, ch. 3).
#'
#' @param fitter The fitting function, such as `rc_powerlaw`.
#' @param discharge,stage The gaugings, as given to the fitting function.
#' @param variance The resolved scheme, its values aligned with the
#'   complete gaugings.
#' @param settings The fitting function's other arguments, as a list.
#' @param warm Function of a fit, returning arguments to override in later
#'   rounds, to start them from that fit. Once the rounds settle from such
#'   a start, the fit is made once more as `settings` has it, under the same
#'   variances, and that fit is the one kept: what it records of its own
#'   search is then whole, and a better fit elsewhere is not missed.
#' @param tol,maxiter Convergence tolerance on the fitted discharges, and
#'   the maximum number of rounds.
#' @return The fit, with the scheme and its estimates in `variance`.
#' @noRd
fit_with_scatter <- function(
  fitter,
  discharge,
  stage,
  variance,
  settings,
  warm = function(fit) list(),
  tol = variance$tol,
  maxiter = variance$maxiter
) {
  # var_const() has no settings for the rounds
  if (is.null(tol)) tol <- 1e-6
  if (is.null(maxiter)) maxiter <- 50
  qh <- drop_incomplete(discharge, stage)
  shape <- scatter_shape(variance)
  known <- if (variance$type == "sum") variance$values else 0
  fit_given <- function(v, settings, variance = var_fixed(v)) {
    do.call(
      fitter,
      c(
        list(discharge = qh$discharge, stage = qh$stage),
        utils::modifyList(settings, list(variance = variance))
      )
    )
  }
  # the first round has no scatter yet: the known variances alone or, where
  # a gauging has none, the fit that knows of none. For proportional
  # scatter that is the proportional fit: an unweighted one can put the
  # curve at no flow under a gauging, whose variance is then nothing.
  fit <- if (all(known > 0)) {
    fit_given(rep_len(known, nrow(qh)), settings)
  } else if (shape == "prop") {
    fit_given(settings = settings, variance = "prop")
  } else {
    fit_given(rep_len(1, nrow(qh)), settings)
  }
  mu <- stats::fitted(fit)
  change_from_mu <- function(fit) {
    max((abs(stats::fitted(fit) - mu) / abs(mu))[mu > 0])
  }
  converged <- FALSE
  warm_rounds <- TRUE
  for (i in seq_len(maxiter)) {
    g <- estimate_scatter(
      qh$discharge - mu,
      mu,
      known = known,
      shape = shape,
      df = residual_df(fit)
    )
    # positive where the curve gives no flow and the scatter there is
    # estimated as nothing
    v <- pmax(known + scatter_at(g, mu)^2, 1e-12 * max(mu)^2)
    from <- if (warm_rounds) warm(fit) else list()
    # a warm start that fails falls back on the settings as given
    fit <- tryCatch(
      fit_given(v, utils::modifyList(settings, from)),
      error = function(e) {
        from <<- list()
        fit_given(v, settings)
      }
    )
    change <- change_from_mu(fit)
    if (change < tol && length(from) > 0) {
      # Settled from a warm start: the fit kept is the one the settings as
      # given lead to, under the same variances. Where that is another fit,
      # the warm starts held the rounds at a poorer one, and the rounds go
      # on without them. If it fails, the warm fit stands.
      full <- tryCatch(fit_given(v, settings), error = function(e) NULL)
      if (!is.null(full)) {
        fit <- full
        change <- change_from_mu(fit)
      }
      warm_rounds <- FALSE
    }
    mu <- stats::fitted(fit)
    if (change < tol) {
      converged <- TRUE
      break
    }
  }
  if (!converged) {
    warning(
      sprintf(
        paste(
          "The scatter did not settle in %d rounds (the fitted discharges",
          "still changed by up to %.2g%% in the last); the fit may not be",
          "reliable. `maxiter` in `var_linear()` or `var_prop()` allows",
          "more rounds. Rounds that never settle say the gaugings cannot",
          "tell the parts of the scatter apart: `var_prop()` alone asks",
          "less of them."
        ),
        maxiter,
        100 * change
      ),
      call. = FALSE
    )
  }
  # The variances are absolute, so there is no scale left to estimate. The
  # underlying model estimated one all the same; it is kept to undo its
  # effect on the model's standard errors.
  fit$model_scale <- fit$rse
  fit$rse <- 1
  fit$irls <- list(iterations = i, converged = converged)
  fit$settings <- utils::modifyList(settings, list(variance = variance))
  variance$scatter_sd <- g
  fit$variance <- variance
  if (variance$type == "sum") {
    fit$gaugings$measurement_sd <- sqrt(known)
  }
  # the call of the fitting function, not of the last round's fit
  fit$call <- sys.call(-1)
  fit
}


#' Limits for a fit with estimated scatter
#'
#' The `method = "delta"` limits of fits made by `fit_with_scatter()`. The
#' curve's standard error is that of the weighted fit behind it, with the
#' variances as finally estimated and taken as known. A new gauging adds
#' the estimated scatter. Its own measurement error, `new_measurement_sd`,
#' is added afterwards, by `predict_rows()`.
#'
#' @param object A fit made by `fit_with_scatter()`.
#' @param new_stage,conflev,predlev,pred_sd As in `predict()`.
#' @return A tibble; see `predict()`.
#' @noRd
scatter_limits <- function(object, new_stage, conflev, predlev, pred_sd) {
  # the weighted fit behind this one: the same model, with variances given
  inner <- object
  inner$settings$variance <- var_fixed(1 / object$weights_used)
  inner$variance <- inner$settings$variance
  level <- 0.95
  out <- stats::predict(inner, new_stage = new_stage, conflev = level)
  quantile_at <- function(lev) {
    stats::qt((1 + lev) / 2, df = residual_df(object))
  }
  se <- (out$ci_upr - out$fit) / quantile_at(level) / object$model_scale
  sd_new <- sqrt(se^2 + scatter_at(object$variance$scatter_sd, out$fit)^2)
  out <- out[c("stage", "fit")]
  if (!is.null(conflev)) {
    out$ci_lwr <- out$fit - quantile_at(conflev) * se
    out$ci_upr <- out$fit + quantile_at(conflev) * se
  }
  if (!is.null(predlev)) {
    out$pi_lwr <- out$fit - quantile_at(predlev) * sd_new
    out$pi_upr <- out$fit + quantile_at(predlev) * sd_new
  }
  if (pred_sd) {
    out$pred_sd <- sd_new
  }
  out
}
