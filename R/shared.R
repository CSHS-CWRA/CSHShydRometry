# Helpers shared by the one- and two-segment models.

#' Confidence and prediction limits for an NLS fit with proportional weights
#'
#' `nlspw` is short for "NLS, proportional weights": these are the limits
#' used under [var_prop()].
#'
#' Builds pointwise interval limits for the [var_prop()] case, where the
#' error standard deviation is taken to be proportional to the mean discharge
#' (constant coefficient of variation). Standard errors of the fitted mean come
#' from the delta method via [investr::predFit()]; the interval half-width uses
#' a Student-t multiplier.
#'
#' @param mod A fitted `nls` model object.
#' @param type `"confidence"` (uncertainty in the mean curve only) or
#'   `"prediction"` (adds the scatter of an individual observation).
#' @param level Coverage probability, e.g. `0.95`.
#' @param stage Numeric vector of stages at which to evaluate the limits.
#' @return A data frame with columns `fit`, `lwr`, `upr`.
#' @details For a confidence interval the half-width is `t * se(fit)`. For a
#'   prediction interval the observation variance `residual.scale^2 / w` is
#'   added, where the prediction-point weight `w = 1/fit^2` reintroduces the
#'   proportional-error assumption (so the added variance grows as `fit^2`).
#' @noRd
nlspw_limits <- function(
  mod,
  stage,
  type = c("confidence", "prediction"),
  level = 0.95
) {
  type <- rlang::arg_match(type)

  ## compute fitted values, se and residual scale for stage values
  nlsw_predfit <- investr::predFit(
    mod,
    newdata = data.frame(stage = stage),
    se.fit = TRUE
  )
  nlsw_se <- nlsw_predfit$se.fit
  nlsw_resscale <- nlsw_predfit$residual.scale
  yp_nlsw <- nlsw_predfit$fit
  nlsw_df <- nlsw_predfit$df

  ## compute weights for predicted values
  wtsp <- 1 / yp_nlsw^2

  ## compute limits for confidence and prediction intervals
  if (type == "confidence") {
    sp <- abs(nlsw_se)
  } else {
    ## prediction limits
    sp <- sqrt(nlsw_se^2 + (nlsw_resscale^2 / wtsp))
  }
  tc <- stats::qt(p = 0.5 + 0.5 * level, df = nlsw_df)
  nlsw_lims <- data.frame(
    fit = yp_nlsw,
    lwr = yp_nlsw - tc * sp,
    upr = yp_nlsw + tc * sp
  )
  nlsw_lims
}


#' Default stage grid for prediction
#'
#' The grid used when `stage` is not supplied: 1000 points spanning the
#' observed stage range. Factored out so that every function taking `stage`
#' treats a missing one the same way -- extrapolating beyond the gaugings is a
#' decision for the caller to make deliberately, not a default.
#'
#' @param object A fitted rating curve carrying `gaugings`.
#' @param n Number of grid points.
#' @return Numeric vector of stage values.
#' @noRd
stage_grid <- function(object, n = 1000) {
  stage <- object[["gaugings"]][["stage"]]
  checkmate::assert_numeric(stage, min.len = 1L, any.missing = FALSE)
  seq(min(stage), max(stage), length.out = n)
}


#' Drop gaugings with a missing stage or discharge
#'
#' @param discharge,stage Vectors of equal length.
#' @return A data frame with columns `discharge` and `stage`, holding the
#'   complete cases.
#' @noRd
drop_incomplete <- function(discharge, stage) {
  keep <- stats::complete.cases(discharge, stage)
  data.frame(discharge = discharge[keep], stage = stage[keep])
}



#' Fit with proportional weights by iterative reweighting
#'
#' Under [var_prop()] the error standard deviation is proportional to
#' the mean discharge, so the weights `1 / fitted^2` depend on the fit itself.
#' The fit is therefore repeated in rounds: fit with the current weights,
#' recompute the weights from the new fitted values, refit. Each round starts
#' from the previous round's estimates. The rounds stop once no fitted
#' discharge changes by more than a fraction `tol` between successive
#' rounds, or after `maxiter` rounds, with a warning.
#'
#' @param fit_fun Function of `(wts, start)` returning a fitted model with a
#'   `predict()` method, and a `coef()` method unless `start` is `NULL`.
#' @param yp Initial fitted discharges, from which the first weights are
#'   computed. Must be positive.
#' @param start Named list of starting values for the first round, or
#'   `NULL` for a model, such as loess, that needs none.
#' @param tol,maxiter Convergence tolerance and maximum number of rounds.
#' @return A list with the final `model`, the `weights` it was fitted with,
#'   and `irls`: a list of the number of `iterations` (rounds) and whether
#'   the rounds `converged`.
#' @noRd
reweight_in_rounds <- function(fit_fun, yp, start, tol, maxiter) {
  converged <- FALSE
  for (i in seq_len(maxiter)) {
    wts <- 1 / yp^2
    mod <- fit_fun(wts, start)
    yp_new <- as.numeric(stats::predict(mod))
    change <- max(abs(yp_new - yp) / abs(yp))
    if (!is.null(start)) {
      start <- as.list(stats::coef(mod))
    }
    yp <- yp_new
    if (change < tol) {
      converged <- TRUE
      break
    }
  }
  if (!converged) {
    warning(
      sprintf(
        paste(
          "Proportional weights did not converge in %d rounds (the fitted",
          "discharges still changed by up to %.2g%% in the last); the fit",
          "may not be reliable. Consider increasing `maxiter` in `var_prop()`."
        ),
        maxiter,
        100 * change
      ),
      call. = FALSE
    )
  }
  list(
    model = mod,
    weights = wts,
    irls = list(iterations = i, converged = converged)
  )
}


#' The loss a fit minimises, for comparing fits from different starts
#'
#' With fixed weights (`var_const()`, `var_spec()`), the weighted residual sum
#' of squares. Under `var_prop()`, the reweighting does not minimise a
#' weighted sum of squares: it settles where the Gamma quasi-likelihood
#' (Wedderburn, 1974) is maximised, so the loss is its negative,
#' `sum(discharge / mu + log(mu))`. Either way, smaller is better, and fits
#' are compared on the objective they actually optimise.
#'
#' @param discharge Observed discharges.
#' @param mu Fitted discharges.
#' @param w Weights, used with fixed weights.
#' @param variance_type The variance scheme's type, such as `"prop"`.
#' @return A single number.
#' @noRd
fit_loss <- function(discharge, mu, w, variance_type) {
  if (variance_type == "prop") {
    return(sum(discharge / mu + log(mu)))
  }
  sum(w * (discharge - mu)^2)
}


#' Predict at stages that may be missing
#'
#' Every `predict()` method returns one row for each stage it is given, with
#' `NA` in every column but `stage` where the stage is `NA`. The models
#' themselves stop on a missing stage ([investr::predFit()] differentiates
#' numerically), so they are given the stages that are present, and their
#' results are put back in place.
#'
#' @param stage The stages asked for, possibly with `NA`s.
#' @param conflev,predlev,pred_sd What was asked for, which decides the
#'   columns.
#' @param compute A function of the stages that are present, returning the
#'   tibble `predict()` gives for them. Not called if every stage is `NA`.
#' @return A tibble with a row for each of `stage`.
#' @noRd
predict_at_present <- function(
  stage,
  conflev,
  predlev,
  compute,
  pred_sd = FALSE
) {
  checkmate::assert_numeric(
    stage,
    min.len = 1,
    finite = TRUE,
    any.missing = TRUE
  )
  present <- !is.na(stage)
  columns <- c(
    "fit",
    if (!is.null(conflev)) c("ci_lwr", "ci_upr"),
    if (!is.null(predlev)) c("pi_lwr", "pi_upr"),
    if (pred_sd) "pred_sd"
  )
  out <- tibble::tibble(stage = stage)
  out[columns] <- NA_real_
  if (any(present)) {
    computed <- compute(stage[present])
    out[present, columns] <- computed[columns]
    # the bootstrap reports how many resamples fitted
    attr(out, "B_success") <- attr(computed, "B_success")
  }
  out
}
