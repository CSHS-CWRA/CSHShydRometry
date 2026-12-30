# Variance schemes whose scatter is estimated alongside known variances:
# var_linear(), and sums such as var_spec() + var_prop().

#' @rdname variance
#' @export
var_linear <- function() {
  new_variance("linear")
}


#' @param e1,e2 Variance schemes to add: `var_spec()` and one of
#'   `var_const()`, `var_prop()` or `var_linear()`, in either order.
#' @rdname variance
#' @export
`+.rc_variance` <- function(e1, e2) {
  if (missing(e2) || !inherits(e1, "rc_variance") ||
    !inherits(e2, "rc_variance")) {
    stop("A variance scheme can only be added to another.", call. = FALSE)
  }
  types <- c(e1$type, e2$type)
  known <- types == "spec"
  if (sum(known) != 1L || !types[!known] %in% c("const", "prop", "linear")) {
    stop(
      "Variance schemes add as `var_spec()` plus one of `var_const()`, ",
      "`var_prop()` or `var_linear()`.",
      call. = FALSE
    )
  }
  new_variance(
    "sum",
    values = list(e1, e2)[[which(known)]]$values,
    scatter = types[!known]
  )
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
#' The fit behind `var_linear()` and sums of schemes. Each gauging's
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
#'   rounds, to start them from that fit.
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
  tol = 1e-6,
  maxiter = 50
) {
  qh <- drop_incomplete(discharge, stage)
  shape <- scatter_shape(variance)
  known <- if (variance$type == "sum") variance$values else 0
  fit_given <- function(v, settings) {
    do.call(
      fitter,
      c(
        list(discharge = qh$discharge, stage = qh$stage),
        utils::modifyList(settings, list(variance = var_spec(var = v)))
      )
    )
  }
  # the first round has no scatter yet: the known variances alone, or an
  # unweighted fit
  v <- rep_len(if (variance$type == "sum") known else 1, nrow(qh))
  fit <- fit_given(v, settings)
  mu <- stats::fitted(fit)
  converged <- FALSE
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
    # a warm start that fails falls back on the settings as given
    fit <- tryCatch(
      fit_given(v, utils::modifyList(settings, warm(fit))),
      error = function(e) fit_given(v, settings)
    )
    mu_new <- stats::fitted(fit)
    change <- max((abs(mu_new - mu) / abs(mu))[mu > 0])
    mu <- mu_new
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
          "reliable."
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
  # the call of the fitting function, not of the last round's fit
  fit$call <- sys.call(-1)
  fit
}


#' Limits for a fit with estimated scatter
#'
#' The `method = "delta"` limits of fits made by `fit_with_scatter()`. The
#' curve's standard error is that of the weighted fit behind it, with the
#' variances as finally estimated and taken as known. A new gauging adds
#' the estimated scatter, but no measurement error of its own, which is not
#' known for a gauging yet to be made.
#'
#' @param object A fit made by `fit_with_scatter()`.
#' @param new_stage,conflev,predlev,pred_sd As in `predict()`.
#' @return A tibble; see `predict()`.
#' @noRd
scatter_limits <- function(object, new_stage, conflev, predlev, pred_sd) {
  # the weighted fit behind this one: the same model, with variances given
  inner <- object
  inner$settings$variance <- var_spec(var = 1 / object$weights_used)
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
