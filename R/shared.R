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



#' Fit, keeping the dates of the gaugings
#'
#' Calls the fitting function again without the dates, which play no part
#' in a fit, then puts them beside the gaugings the fit kept.
#'
#' @param fitter The fitting function.
#' @param args Its arguments, with `discharge`, `stage` and `date`
#'   evaluated.
#' @return The fit, with a `date` column in its `gaugings`.
#' @noRd
fit_keeping_dates <- function(fitter, args) {
  date <- check_dates(args$date, length(args$discharge), "date")
  kept <- !Reduce(
    `|`,
    missing_values(args$discharge, args$stage, args$measurement_sd)
  )
  args$date <- NULL
  args$data <- NULL
  fit <- do.call(fitter, args)
  fit$gaugings$date <- date[kept]
  # the call of the fitting function, as typed, not the one made here
  fit$call <- sys.call(-1)
  fit
}


# Where each of a gauging's values is missing: its discharge, its stage
# and its measurement uncertainty, where each gauging has its own. A list
# of logical vectors.
missing_values <- function(discharge, stage, measurement_sd) {
  out <- list(discharge = is.na(discharge), stage = is.na(stage))
  # one value for every gauging, or of a wrong length, is checked elsewhere
  if (length(measurement_sd) == length(discharge)) {
    out[["`measurement_sd`"]] <- is.na(measurement_sd)
  }
  out
}


#' The gaugings a fit can use
#'
#' Those with nothing missing. Any other is an error, or under
#' `na_action = "drop"` is left out, with a message saying how many.
#'
#' @param discharge,stage Vectors of equal length.
#' @param measurement_sd The standard deviation of each measured discharge,
#'   or `NULL`.
#' @param na_action `"error"` or `"drop"`.
#' @return A logical vector: which gaugings to keep.
#' @noRd
usable_gaugings <- function(discharge, stage, measurement_sd, na_action) {
  missing <- missing_values(discharge, stage, measurement_sd)
  keep <- !Reduce(`|`, missing)
  if (all(keep)) {
    return(keep)
  }
  counts <- vapply(missing, sum, integer(1))
  counts <- counts[counts > 0]
  where <- paste0(names(counts), ": ", counts, collapse = ", ")
  if (na_action == "error") {
    stop(
      sum(!keep), " of ", length(keep), " gaugings ",
      if (sum(!keep) == 1) "has" else "have", " a missing value (", where,
      "). Remove them, or fit without them with `na_action = \"drop\"`.",
      call. = FALSE
    )
  }
  message(
    "Fitted without ", sum(!keep), " of ", length(keep),
    " gaugings, which have a missing value (", where, ")."
  )
  keep
}


# No power law gives a negative discharge. A discharge of zero is a
# gauging of no flow, which the power-law fits take.
check_discharge <- function(discharge) {
  n <- sum(discharge < 0, na.rm = TRUE)
  if (n > 0) {
    stop(
      n, if (n == 1) " gauging has" else " gaugings have",
      " a negative discharge, which this fit cannot use. Fit without ",
      if (n == 1) "it" else "them", ".",
      call. = FALSE
    )
  }
}


# Where the scatter vanishes with the flow, a gauging of no flow is exact:
# the curve gives no flow at its stage, nor below it. Returns the highest
# stage with no flow, and stops if a gauging at or below it has flow.
no_flow_bound <- function(discharge, stage) {
  dry <- discharge == 0
  bound <- max(stage[dry])
  clash <- !dry & stage <= bound
  if (any(clash)) {
    stop(
      "A gauging has no flow at stage ", format(bound), ", and ",
      sum(clash), if (sum(clash) == 1) " gauging" else " gaugings",
      " at or below that stage ", if (sum(clash) == 1) "has" else "have",
      " flow. Where the scatter is proportional to the flow, as here, a ",
      "gauging of no flow is exact, and one curve cannot hold both: the ",
      "control may have changed between them. `var_const()` and ",
      "`var_linear()` leave scatter at no flow, and take both.",
      call. = FALSE
    )
  }
  bound
}


#' Fit around gaugings of no flow, taken as exact
#'
#' Where the scatter vanishes with the flow, as under `var_prop()`,
#' `var_power()` and on the log scale, a gauging of no flow has no scatter:
#' the curve gives no flow at its stage, so the offset is at or above it.
#' Such a gauging cannot be weighed in the least squares, where its weight
#' is infinite. It bounds the offset instead: the gaugings with flow are
#' fitted, and if they put the offset below the highest stage with no
#' flow, they are fitted again with the offset held there.
#'
#' @param fitter The fitting function, which has an `offset` argument.
#' @param discharge,stage The gaugings, complete, some with no flow.
#' @param settings The fitting function's other arguments, as a list.
#' @return The fit, with every gauging in `gaugings` and the settings as
#'   given, so that a refit meets the gaugings of no flow again.
#' @noRd
fit_above_no_flow <- function(fitter, discharge, stage, settings) {
  dry <- discharge == 0
  bound <- no_flow_bound(discharge, stage)
  if (!is.null(settings$offset) && settings$offset < bound) {
    stop(
      "`offset` is below a gauging with no flow, at stage ", format(bound),
      ": the offset is at or above it.",
      call. = FALSE
    )
  }
  flowing <- list(discharge = discharge[!dry], stage = stage[!dry])
  fit <- do.call(fitter, c(flowing, settings))
  # of two segments, the lower one's offset
  if (fit$curve_parameters$c[1] < bound) {
    # ponytail: takes the bounded fit to lie on the bound, which holds
    # where the loss has one dip in the offset; bound the search itself
    # if a fit is ever found to have two.
    held <- utils::modifyList(settings, list(offset = bound))
    fit <- do.call(fitter, c(flowing, held))
  }
  fit$gaugings <- tibble::tibble(discharge = discharge, stage = stage)
  if (!is.null(fit$weights_used)) {
    # no scatter at no flow: an infinite weight
    weights <- rep(Inf, length(dry))
    weights[!dry] <- fit$weights_used
    fit$weights_used <- weights
  }
  fit$settings <- settings
  # the call of the fitting function, as typed, not the ones made here
  fit$call <- sys.call(-1)
  fit
}


# A power law needs more gaugings than it has parameters to estimate.
check_enough_gaugings <- function(n, n_par) {
  if (n <= n_par) {
    stop(
      "The curve has ", n_par, " parameters to estimate, and needs more ",
      "gaugings than that: there ", if (n == 1) "is " else "are ", n, ".",
      call. = FALSE
    )
  }
}


#' Fit a power law, from a second starting offset if the first fails
#'
#' `nls()` needs a starting value for the offset, and can fail from a poor
#' one. The usual start is a tenth of the gauged range below the lowest
#' gauging. If the fit fails from there, it is tried once more from the
#' offset that suits the gaugings best on the log-log scale, where the
#' other two parameters are a straight line's. A fit that succeeds from
#' the usual start is not affected. If it fails again, the error says
#' what the gaugings show and what to do about it.
#'
#' @param fit_from Function of a starting offset, returning a fit.
#' @param discharge,stage The gaugings with flow.
#' @param offset The offset, if given: the only "start" there is.
#' @return What `fit_from()` returns.
#' @noRd
fit_from_offsets <- function(fit_from, discharge, stage, offset) {
  low <- min(stage)
  span <- diff(range(stage))
  first <- if (is.null(offset)) low - 0.1 * span else offset
  fit <- tryCatch(fit_from(first), error = function(e) e)
  if (!inherits(fit, "error")) {
    return(fit)
  }
  advice <- paste0(
    "Check the gaugings with `plot(stage ~ discharge)`. With few of ",
    "them, or scatter that is large beside the range they cover, a power ",
    "law may ask too much: `rc_powerlaw_log()` and `rc_poly()` are other ",
    "curves to try."
  )
  if (!is.null(offset)) {
    stop(
      "The power law could not be fitted with the offset at ",
      format(offset), ". ", advice, " (nls() said: ",
      conditionMessage(fit), ")",
      call. = FALSE
    )
  }
  # ponytail: a grid of 40 offsets, from a thousandth of the gauged range
  # below the lowest gauging to ten times it; search between grid points
  # if a fit is ever found to need it.
  depth <- span * 10^seq(-3, 1, length.out = 40)
  rss <- vapply(
    depth,
    function(d) {
      sum(stats::residuals(stats::lm(log(discharge) ~ log(stage - low + d)))^2)
    },
    numeric(1)
  )
  best <- which.min(rss)
  again <- tryCatch(fit_from(low - depth[best]), error = function(e) e)
  if (!inherits(again, "error")) {
    return(again)
  }
  shows <- if (best == length(depth)) {
    paste0(
      "they are fitted better the lower the offset is put, so they do ",
      "not say where the flow would stop. "
    )
  } else if (best == 1) {
    paste0(
      "they put the offset at the lowest gauged stage, ", format(low),
      ", where the curve cannot be fitted. "
    )
  } else {
    ""
  }
  stop(
    "The power law could not be fitted to these gaugings: ", shows,
    "If the stage of zero flow is known, say from a survey of the ",
    "control, give it as `offset`, which leaves less to estimate. ",
    advice, " (nls() said: ", conditionMessage(fit), ")",
    call. = FALSE
  )
}


# Dates or date-times, one per gauging; returned unchanged.
check_dates <- function(date, n, name) {
  if (!inherits(date, c("Date", "POSIXct")) || length(date) != n) {
    stop(
      "`", name, "` must be dates or date-times, one for each gauging.",
      call. = FALSE
    )
  }
  date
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
#' With fixed weights (`var_const()`, or variances that are known), the weighted residual sum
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


#' The rows of a prediction: one for every stage asked for
#'
#' What `predict()` does the same way for every kind of fit. A missing
#' stage comes back as a row of `NA`. A stage at or below a power law's
#' offset has no flow: the curve is flat at zero there, so its confidence
#' limits are zero too, and a gauging scatters about zero as the variance
#' scheme says. Every row is marked as within the gauged stages or not.
#' The measurement uncertainty of a new gauging is added last, to whatever
#' the fit gave.
#'
#' @param object The fit.
#' @param new_stage The stages asked for, or `NULL` for the fit's own grid.
#' @param conflev,predlev As given to `predict()`.
#' @param pred_sd Whether to add the `pred_sd` column: `include_pred_sd`
#'   of `predict()`.
#' @param dry Whether stages at or below the offset are filled in here.
#'   `FALSE` where `compute` deals with them itself: the bootstrap and the
#'   Bayesian fits, whose resamples and draws each have their own offset.
#' @param compute A function of the stages that are left, returning their
#'   rows.
#' @param new_measurement_sd As given to `predict()`: one standard
#'   deviation, or one for each stage.
#' @return A tibble: `stage`, `fit`, the columns asked for, and
#'   `extrapolated`.
#' @noRd
predict_rows <- function(
  object,
  new_stage,
  conflev,
  predlev,
  pred_sd,
  dry,
  compute,
  new_measurement_sd = 0
) {
  check_level(conflev, "conflev")
  check_level(predlev, "predlev")
  checkmate::assert_numeric(
    new_measurement_sd,
    lower = 0,
    finite = TRUE,
    min.len = 1L
  )
  if (!length(new_measurement_sd) %in% c(1L, length(new_stage))) {
    stop(
      "`new_measurement_sd` must be one standard deviation, or one for ",
      "each stage in `new_stage`.",
      call. = FALSE
    )
  }
  gauged <- range(object$gaugings$stage)
  rows <- function(stage, m) {
    add_measurement(compute(stage), object, m, predlev, pred_sd)
  }
  finish <- function(out) {
    out$extrapolated <- out$stage < gauged[1] | out$stage > gauged[2]
    out
  }
  if (is.null(new_stage)) {
    return(finish(rows(NULL, new_measurement_sd)))
  }
  # NA stages are allowed; Inf is an error
  checkmate::assert_numeric(
    new_stage,
    min.len = 1,
    finite = TRUE,
    any.missing = TRUE
  )
  m <- rep_len(new_measurement_sd, length(new_stage))
  dry <- dry & !is.na(new_stage) & new_stage <= offset_of(object)
  ask <- !is.na(new_stage) & !dry
  if (all(ask)) {
    return(finish(rows(new_stage, m)))
  }
  columns <- c(
    "fit",
    if (!is.null(conflev)) c("ci_lwr", "ci_upr"),
    if (!is.null(predlev)) c("pi_lwr", "pi_upr"),
    if (pred_sd) "pred_sd"
  )
  out <- tibble::tibble(stage = new_stage)
  out[columns] <- NA_real_
  if (any(ask)) {
    computed <- rows(new_stage[ask], m[ask])
    out[ask, columns] <- computed[columns]
    # the bootstrap reports how many resamples fitted
    attr(out, "B_success") <- attr(computed, "B_success")
  }
  if (any(dry)) {
    out[dry, columns] <- 0
    # a fit on the log scale scatters in proportion to the flow; either
    # way, the gauging's own measurement error is added
    sd0 <- if (inherits(object, "rc_powerlaw_log")) {
      0
    } else {
      scatter_sd(object, 0)
    }
    sd0 <- sqrt(sd0^2 + m[dry]^2)
    if (!is.null(predlev)) {
      half <- stats::qt(1 - (1 - predlev) / 2, residual_df(object)) * sd0
      out$pi_lwr[dry] <- -half
      out$pi_upr[dry] <- half
    }
    if (pred_sd) {
      out$pred_sd[dry] <- sd0
    }
  }
  finish(out)
}


#' Add a new gauging's measurement uncertainty to a prediction
#'
#' The prediction limits and `pred_sd` a fit gives are for the scatter its
#' variance scheme describes. A gauging measured with standard deviation
#' `m` scatters by that much more, independently, so the variances add.
#'
#' For a least-squares fit the limits are the curve plus or minus a t
#' quantile times a standard deviation, on the scale the model is fitted
#' on, so that standard deviation is read back from them and widened. For
#' a Bayesian fit they are quantiles of the posterior predictive
#' distribution, found again with each draw's scatter widened.
#'
#' @param out Rows from a fit's `predict()` method.
#' @param object The fit.
#' @param m The standard deviations to add: one, or one for each row.
#' @param predlev,pred_sd As in `predict_rows()`.
#' @return `out`, with `pi_lwr`, `pi_upr` and `pred_sd` widened.
#' @noRd
add_measurement <- function(out, object, m, predlev, pred_sd) {
  if (!anyNA(m) && all(m == 0)) {
    return(out)
  }
  m <- rep_len(m, nrow(out))
  if (pred_sd) {
    out$pred_sd <- sqrt(out$pred_sd^2 + m^2)
  }
  if (is.null(predlev)) {
    return(out)
  }
  if (inherits(object, "rc_bayes")) {
    limits <- bayes_prediction_limits(object, out$stage, predlev, m)
    out$pi_lwr <- limits$lwr
    out$pi_upr <- limits$upr
    return(out)
  }
  quantile <- stats::qt((1 + predlev) / 2, df = residual_df(object))
  half <- quantile * sqrt(((out$pi_upr - out$fit) / quantile)^2 + m^2)
  lwr <- out$fit - half
  upr <- out$fit + half
  if (inherits(object, "rc_powerlaw_log")) {
    # ponytail: a lognormal gauging plus a normal measurement error has no
    # simple quantile. Where there is flow, the error is taken to the log
    # scale to first order, as `m / fit`; good while it is a small part
    # of the flow.
    flow <- !is.na(out$fit) & out$fit > 0
    sd_log <- sqrt(
      (log(out$pi_upr / out$fit) / quantile)^2 + (m / out$fit)^2
    )
    lwr[flow] <- (out$fit * exp(-quantile * sd_log))[flow]
    upr[flow] <- (out$fit * exp(quantile * sd_log))[flow]
  }
  out$pi_lwr <- lwr
  out$pi_upr <- upr
  out
}


# A level for limits: one number between 0 and 1, or NULL for no limits.
check_level <- function(level, name) {
  if (is.null(level) || checkmate::test_number(level, lower = 0, upper = 1)) {
    return(invisible())
  }
  percent <- checkmate::test_number(level, lower = 1, upper = 100)
  stop(
    "`", name, "` must be one number between 0 and 1, such as 0.95 for ",
    "95% limits",
    if (percent) paste0(": for ", level, "% limits, give ", level / 100),
    ".",
    call. = FALSE
  )
}


# The fitting functions take the discharge first and the data frame by
# name. A data frame given first, as a pipe gives it, is an easy slip, and
# the errors it otherwise leads to do not name it. `discharge` is the
# first argument, captured with rlang::enquo().
check_data_not_first <- function(discharge, fitter) {
  first <- tryCatch(rlang::eval_tidy(discharge), error = function(e) NULL)
  if (is.data.frame(first)) {
    stop(
      "The first argument is a data frame, where the discharge goes. ",
      "Give the data frame by name, after the discharge and the stage: `",
      fitter, "(discharge, stage, data = gaugings)`.",
      call. = FALSE
    )
  }
}


# The value of an argument about new gaugings, which may use the columns
# of `new_data`. `quo` is the argument, captured with rlang::enquo().
in_new_data <- function(quo, new_data) {
  checkmate::assert_data_frame(new_data, null.ok = TRUE)
  rlang::eval_tidy(quo, new_data)
}


# The stage at or below which a power law carries no flow, or -Inf for a
# curve with no offset.
offset_of <- function(object) {
  pars <- object$curve_parameters
  c(pars[["c"]], pars[["c1"]], -Inf)[1]
}
