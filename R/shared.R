# What the fitting functions share: checks on their arguments, the gaugings
# they keep, and the steps that several of them fit by. Fits made in
# rounds to estimate scatter beside known variances are in scatter.R.


# -- Checks on the arguments ------------------------------------------------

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


# The value of an argument about new gaugings, which may use the columns
# of `new_data`. `quo` is the argument, captured with rlang::enquo().
in_new_data <- function(quo, new_data) {
  checkmate::assert_data_frame(new_data, null.ok = TRUE)
  rlang::eval_tidy(quo, new_data)
}


# -- The gaugings a fit keeps -----------------------------------------------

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


# -- Fits made by fitting again, by the same function -----------------------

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


# -- Steps of a fit ---------------------------------------------------------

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


# -- Read from a fit --------------------------------------------------------

# The stage at or below which a power law carries no flow, or -Inf for a
# curve with no offset.
offset_of <- function(object) {
  pars <- object$curve_parameters
  c(pars[["c"]], pars[["c1"]], -Inf)[1]
}
