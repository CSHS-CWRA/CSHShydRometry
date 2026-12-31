# Fitting the two-segment power-law rating curve.

#' Fit a two-segment power-law rating curve
#'
#' Fits two power laws that join at a breakpoint stage, for a river whose
#' hydraulic control changes as it rises: a riffle that drowns out, or a
#' channel that spills onto a floodplain. The breakpoint is estimated
#' with the two power laws, by nonlinear least squares on the original
#' scale of discharge, unless it is given.
#'
#' A two-segment curve has six parameters where [rc_powerlaw()] has
#' three, so it asks much more of the gaugings: plenty of them on each
#' side of the breakpoint, and a change of control that shows in them.
#' Fit a single power law first, and move to two segments only if its
#' residuals bend at some stage, as [plot()][plot.rating_curve] with
#' `what = "percent"` shows. Read the printed fit before using it: an
#' exponent far from the 1.5 to 2.7 that weirs and channels give, or
#' standard errors as large as the estimates, says the gaugings do not
#' support two segments.
#'
#' @inheritParams rc_powerlaw
#' @param combine How the two segments combine above the
#'   breakpoint. `"replace"` (the default): the upper power law takes over
#'   from the lower one, with its coefficient set so that the two meet at the
#'   breakpoint. `"add"`: the upper power law adds to the discharge the
#'   lower one carries at the breakpoint, which stays as it is at higher
#'   stages. `"growing"`: both power laws carry flow above the breakpoint,
#'   the lower one still rising with stage, as when flow spills onto a
#'   floodplain while the channel goes on carrying more. See Details.
#' @param breakpoint A stage to hold the breakpoint `k` at, known from
#'   the site: the standard errors and limits then carry no uncertainty in
#'   it. Holding it at the estimate of an earlier fit treats an estimate
#'   as known, and makes the limits narrower than they should be. `NULL`,
#'   the default, estimates it, and then the next two arguments say where
#'   to look. Neither can be given with `breakpoint`.
#' @param breakpoint_range The lowest and the highest stage the estimated
#'   breakpoint may take. `NULL`, the default, keeps at least three
#'   gaugings in each segment.
#' @param breakpoint_start The stage to start looking for the breakpoint
#'   from, or several, each tried in turn. `NULL`, the default, tries 10
#'   spread evenly across the range. See Details.
#' @param variance `r lifecycle::badge("experimental")` How the gaugings
#'   scatter about the curve, beyond any `measurement_sd`: `var_prop()`
#'   (or `"prop"`, the default), `var_const()` (or `"const"`) or
#'   `var_linear()` (or `"linear"`). See [variance].
#' @param offset The offset of the lower segment, `c1` in Details: the
#'   stage at which the flow would stop. `NULL` (the default) estimates it;
#'   a known value, below every gauged stage with flow, holds it fixed.
#' @param nls_control Settings for [stats::nls()], as from [stats::nls.control()].
#'   The fit uses the `"port"` algorithm, which ignores `tol`; its own
#'   settings, such as `rel.tol`, can be added to the list (see
#'   [stats::nls()]).
#'
#' @details
#' With `h` the stage, the curve below the breakpoint `k` is
#' `a1 (h - c1)^b1` however the segments combine. Above it:
#'
#' * `"replace"`: `a2 (h - c2)^b2`, with `a2` set so the segments meet at
#'   `k`.
#' * `"add"`: `a1 (k - c1)^b1 + a2 (h - k)^b2`.
#' * `"growing"`: `a1 (h - c1)^b1 + a2 (h - k)^b2`.
#'
#' `"add"` and `"growing"` differ in the lower power law above the
#' breakpoint: `"add"` holds it at its discharge at `k`, and `"growing"`
#' lets it rise. Under `"add"` with `b2 > 1`, discharge stops rising with
#' stage for an instant at the breakpoint. `"growing"` is the form BaRatin
#' uses for a control that adds to another.
#'
#' The fit keeps the parameters within limits: the exponents `b1` and
#' `b2` between 0 and 4, the coefficients at or above zero, the lower
#' offset `c1` below the lowest gauging with flow, and the breakpoint
#' with at least three gaugings on each side. An exponent that ends on a
#' limit was not settled by the gaugings; printing the fit says so.
#'
#' Fitting proceeds in three steps, the last two repeated for each starting
#' breakpoint:
#' \enumerate{
#'   \item Choose the breakpoint search range (from `breakpoint_range`, or a default
#'         that leaves at least three gaugings in each segment) and the
#'         starting breakpoints to try.
#'   \item Derive starting values for the segment parameters by splitting the
#'         data at the starting breakpoint and fitting a linear model to each
#'         segment on the log-log scale (`log(discharge) ~ log(stage - c)`);
#'         `a = exp(intercept)`, `b = slope`.
#'   \item Fit all parameters jointly with [stats::nls()] using the "port"
#'         algorithm (which supports the box constraints in `lower`/`upper`).
#'         Under `var_prop()` this fit is repeated, updating the weights
#'         from the current fitted values and starting from the previous
#'         estimates, until the fitted discharges stabilise.
#' }
#'
#' The two-segment fit is sensitive to where it starts: from some starting
#' breakpoints `nls()` fails outright, and from others it settles on a
#' local optimum. Trying several starts guards against both. Of the fits that
#' succeed, the one kept has the smallest loss, the quantity the fit
#' minimises. Under [var_const()], and wherever `measurement_sd` is
#' given, that is the weighted residual sum of squares. Under [var_prop()] it is not what you might
#' expect: the reweighting does not minimise the sum of squared relative
#' residuals, but settles where the Gamma quasi-likelihood is maximised, so
#' the loss is `sum(discharge / fitted + log(fitted))`. See Wedderburn (1974)
#' for quasi-likelihood. Under [var_prop()], fits whose reweighting converged
#' are preferred. What each start led to is recorded in `breakpoint_search`.
#' With `measurement_sd` or [var_linear()], the search recorded is the one
#' made with the variances as finally estimated.
#'
#' Each start costs a full fit, and the bootstrap (`predict(method = "boot")`)
#' repeats the same search for every resample. That is deliberate: a resample's best fit is
#' often found from a different start than the original's, so starting the
#' resamples only from the original estimate, or only from the optima the
#' original search found, would understate the uncertainty in the breakpoint.
#' A single `breakpoint_start` makes both the fit and the bootstrap faster, but both
#' then rest on that one start.
#'
#' @section Gaugings of no flow:
#' A gauging with a discharge of zero is used as [rc_powerlaw()] uses it;
#' see "Gaugings of no flow" there. Under [var_prop()] it is exact, and
#' keeps the lower segment's offset, `c1`, at or above its stage, where
#' it is then held without uncertainty, as [rc_powerlaw()] explains.
#' Under the other variance schemes it is a gauging like any other.
#'
#' @return An object of class `c("rc_powerlaw2", "rating_curve")`; see
#'   [rating_curve] for its contents. `curve_parameters` holds the
#'   parameters by type, one value per segment. One of them is not
#'   estimated but follows from the others: under `"replace"`, `a2`, the
#'   value at which the segments meet at the breakpoint, and under `"add"`
#'   and `"growing"`, `c2`, which is `k`, since the upper segment is
#'   measured from the breakpoint. `coef()` gives the same values by their
#'   model names (`a1`, `b1`, `c1`, ...), and printing the fit shows them
#'   with their standard errors. That one has none, and nor has the
#'   breakpoint `k`: the curve has a corner there, and the approximation
#'   behind the standard errors does not hold for it. A given `offset` or
#'   `breakpoint` has none either, being known. `breakpoint_search` is a
#'   tibble with
#'   a row per starting breakpoint tried, `start`: the estimated breakpoint
#'   `k` it led to and the `loss` of that fit (see Details), both `NA`
#'   where the fit failed.
#' @references Wedderburn, R. W. M. (1974). Quasi-likelihood functions,
#'   generalized linear models, and the Gauss-Newton method. *Biometrika*,
#'   61(3), 439-447. \doi{10.1093/biomet/61.3.439}
#' @seealso [predict()][predict.rating_curve] for discharge at given stages,
#'   with confidence and prediction limits.
#' @examples
#' # The Thompson is close to a single control, so its two-segment fit needs
#' # proportional weights to converge.
#' fit <- rc_powerlaw2(discharge, stage, data = thompson)
#' fit
#' coef(fit)
#'
#' # what each starting breakpoint led to
#' fit$breakpoint_search
#'
#' predict(fit, new_stage = c(1, 3, 6), conflev = 0.95)
#'
#' # A river with a clearer change of control is far less fussy. The Ardeche
#' # at Sauze, in the RBaM package, fits however the segments combine, and
#' # carries a reported uncertainty for every gauging.
#' if (requireNamespace("RBaM", quietly = TRUE)) {
#'   sauze <- sauze()
#'   repl <- rc_powerlaw2(
#'     discharge,
#'     stage,
#'     data = sauze,
#'     breakpoint_start = 1
#'   )
#'   add <- rc_powerlaw2(
#'     discharge,
#'     stage,
#'     data = sauze,
#'     combine = "add",
#'     breakpoint_start = 1
#'   )
#'   c(replace = repl$curve_parameters[["k"]], add = add$curve_parameters[["k"]])
#'
#'   # the reported uncertainty of each gauging, and scatter beyond it
#'   rc_powerlaw2(
#'     discharge,
#'     stage,
#'     data = sauze,
#'     measurement_sd = uncertainty_sd,
#'     breakpoint_start = 1
#'   )
#'
#'   # the breakpoint held at a stage
#'   rc_powerlaw2(discharge, stage, data = sauze, breakpoint = 1.6)
#' }
#' @export
rc_powerlaw2 <- function(
  discharge,
  stage,
  ...,
  data = NULL,
  date = NULL,
  na_action = c("error", "drop"),
  measurement_sd = 0,
  combine = c("replace", "add", "growing"),
  breakpoint = NULL,
  breakpoint_range = NULL,
  breakpoint_start = NULL,
  variance = var_prop(),
  offset = NULL,
  nls_control = stats::nls.control(maxiter = 1000)
) {
  # -- The arguments. `discharge`, `stage`, `measurement_sd` and `date`
  # may be vectors, or use the columns of `data`.
  check_data_not_first(rlang::enquo(discharge), "rc_powerlaw2")
  rlang::check_dots_empty()
  checkmate::assert_data_frame(data, null.ok = TRUE)
  rlang::check_required(discharge)
  rlang::check_required(stage)
  discharge <- rlang::eval_tidy(rlang::enquo(discharge), data)
  stage <- rlang::eval_tidy(rlang::enquo(stage), data)
  measurement_sd <- rlang::eval_tidy(rlang::enquo(measurement_sd), data)
  date <- rlang::eval_tidy(rlang::enquo(date), data)
  if (!is.null(date)) {
    return(fit_keeping_dates(rc_powerlaw2, as.list(environment())))
  }
  combine <- rlang::arg_match(combine)
  checkmate::assert_numeric(discharge, min.len = 1L)
  checkmate::assert_numeric(stage, len = length(discharge))
  checkmate::assert_number(breakpoint, finite = TRUE, null.ok = TRUE)
  checkmate::assert_numeric(
    breakpoint_range,
    len = 2L,
    any.missing = FALSE,
    sorted = TRUE,
    null.ok = TRUE
  )
  checkmate::assert_numeric(
    breakpoint_start,
    min.len = 1L,
    finite = TRUE,
    null.ok = TRUE
  )
  k_given <- !is.null(breakpoint)
  if (k_given && !(is.null(breakpoint_range) && is.null(breakpoint_start))) {
    stop(
      "`breakpoint` holds the breakpoint at a stage, which leaves nothing ",
      "to search for: give it without `breakpoint_range` and ",
      "`breakpoint_start`.",
      call. = FALSE
    )
  }
  checkmate::assert_number(offset, null.ok = TRUE, finite = TRUE)
  checkmate::assert_list(nls_control, names = "named")

  # -- The gaugings with nothing missing, and the variance scheme, which
  # holds their measurement uncertainties.
  na_action <- rlang::arg_match(na_action)
  measurement_sd <- check_measurement_sd(measurement_sd, length(discharge))
  keep <- usable_gaugings(discharge, stage, measurement_sd, na_action)
  variance <- resolve_variance(
    variance,
    keep = keep,
    fitter = "rc_powerlaw2",
    measurement_sd = measurement_sd
  )
  discharge <- discharge[keep]
  stage <- stage[keep]
  check_discharge(discharge)

  # the arguments to fit these gaugings again with, as the bootstrap does:
  # without them, a refit would silently fall back on the defaults
  settings <- list(
    combine = combine,
    breakpoint = breakpoint,
    breakpoint_range = breakpoint_range,
    breakpoint_start = breakpoint_start,
    variance = variance,
    offset = offset,
    nls_control = nls_control
  )

  # -- Fits made by fitting more than once, each time by this function:
  # scatter estimated beside variances that are known, and gaugings of no
  # flow taken as exact.
  if (has_scatter(variance)) {
    # Later rounds start from the breakpoint of the round before, not from
    # every starting breakpoint again: the variances change little from
    # round to round, and the search is the costly part. The last fit is
    # searched for in full again (see `fit_with_scatter()`), so that
    # `breakpoint_search` is the search under the final variances.
    warm <- function(fit) {
      if (k_given) list() else list(breakpoint_start = fit$curve_parameters$k)
    }
    return(fit_with_scatter(rc_powerlaw2, discharge, stage, settings, warm))
  }
  flowing <- discharge > 0
  if (any(!flowing) && variance$type == "prop") {
    # the scatter vanishes with the flow: a gauging of no flow is exact
    return(fit_above_no_flow(rc_powerlaw2, discharge, stage, settings))
  }
  if (!is.null(offset) && offset >= min(stage[flowing])) {
    stop(
      "`offset` must be below every gauged stage with flow.",
      call. = FALSE
    )
  }
  n <- length(stage)
  if (n < 7) {
    stop(
      "A two-segment curve needs at least 7 gaugings: there ",
      if (n == 1) "is " else "are ", n, ".",
      call. = FALSE
    )
  }

  # -- The breakpoint: the range it is searched for in, and the stages
  # the search starts from. The range is `breakpoint_range`, or by default
  # leaves at least 3 gaugings in each segment. The starting stages are
  # those given, or 10 across the range.
  sorted <- sort(stage)
  k_start <- if (k_given) breakpoint else breakpoint_start
  if (k_given) {
    k_range <- c(breakpoint, breakpoint)
  } else if (!is.null(breakpoint_range)) {
    inside <- breakpoint_range[1] > sorted[3] &&
      breakpoint_range[2] < sorted[n - 2]
    if (!inside) {
      stop(
        "`breakpoint_range` must leave at least 3 gaugings in each segment.",
        call. = FALSE
      )
    }
    if (any(k_start < breakpoint_range[1] | k_start > breakpoint_range[2])) {
      stop(
        "`breakpoint_start` must lie within `breakpoint_range`.",
        call. = FALSE
      )
    }
    k_range <- breakpoint_range
  } else {
    k_range <- c(sorted[3] + 0.001, sorted[n - 2] - 0.001)
    if (any(k_start < k_range[1] | k_start > k_range[2])) {
      stop(
        "`breakpoint_start` must leave at least 3 gaugings in each segment.",
        call. = FALSE
      )
    }
  }
  if (is.null(k_start)) {
    k_start <- seq(k_range[1], k_range[2], length.out = 12L)[2:11]
  }

  # -- The curve (see Details in the help). The lower power law gives
  # no flow at or below its offset. Under "replace" the upper one has no
  # a2 to estimate: its coefficient, a1 (k - c1)^b1 / (k - c2)^b2, is what
  # makes the two segments meet at the breakpoint.
  formula <- switch(
    combine,
    replace = discharge ~ ifelse(
      stage < k,
      a1 * pmax(stage - c1, 0)^b1,
      (a1 * (k - c1)^b1 / (k - c2)^b2) * (stage - c2)^b2
    ),
    # the upper power law adds to the lower one's discharge at k
    add = discharge ~ ifelse(
      stage < k,
      a1 * pmax(stage - c1, 0)^b1,
      a1 * (k - c1)^b1 + a2 * (stage - k)^b2
    ),
    # both carry flow above the breakpoint, the lower one still rising
    growing = discharge ~ ifelse(
      stage < k,
      a1 * pmax(stage - c1, 0)^b1,
      a1 * (stage - c1)^b1 + a2 * (stage - k)^b2
    )
  )
  # A given offset or breakpoint enters the curve as a number, not a
  # parameter. Held by equal bounds instead, it would still count as
  # estimated in the standard errors and the degrees of freedom.
  given <- list(c1 = offset, k = breakpoint)
  given <- given[!vapply(given, is.null, logical(1))]
  if (length(given)) {
    formula <- stats::as.formula(do.call(substitute, list(formula, given)))
  }
  # the parameters nls() estimates, in its order, and their bounds
  estimated <- setdiff(
    if (combine == "replace") {
      c("a1", "b1", "c1", "b2", "c2", "k")
    } else {
      c("a1", "b1", "c1", "a2", "b2", "k")
    },
    names(given)
  )
  lower <- c(
    a1 = 0,
    b1 = 0,
    c1 = -Inf,
    a2 = 0,
    b2 = 0,
    c2 = -Inf,
    k = k_range[1]
  )
  upper <- c(
    a1 = Inf,
    b1 = 4,
    c1 = min(stage[flowing]) - 0.001,
    a2 = Inf,
    b2 = 4,
    c2 = max(stage),
    k = k_range[2]
  )
  gaugings <- data.frame(discharge = discharge, stage = stage)
  fit_nls <- function(wts, start) {
    stats::nls(
      formula,
      data = cbind(gaugings, wts = wts),
      weights = wts,
      start = start,
      lower = lower[estimated],
      upper = upper[estimated],
      control = nls_control,
      algorithm = "port"
    )
  }

  # -- The fit, from one starting breakpoint.
  fit_from <- function(k_start) {
    # Starting values: split the gaugings at the starting breakpoint, and
    # fit each part as a straight line on the log-log scale, since
    # log(discharge) = log(a) + b log(stage - c) is linear in log(a) and b
    # once c is fixed. Only gaugings with flow can be logged.
    below <- gaugings[stage < k_start & flowing, ]
    above <- gaugings[stage >= k_start & flowing, ]
    # the lower segment, with its offset a little below its lowest gauging
    c1 <- if (is.null(offset)) {
      min(below$stage) - 0.1 * diff(range(below$stage))
    } else {
      offset
    }
    line <- stats::coef(
      stats::lm(log(below$discharge) ~ log(below$stage - c1))
    )
    start <- list(a1 = exp(line[[1]]), b1 = line[[2]], c1 = c1, k = k_start)
    # the upper segment, by how it joins the lower one
    if (combine == "replace") {
      # a power law of its own, with its offset between c1 and k
      start$c2 <- 0.5 * (k_start + c1)
      line <- stats::coef(
        stats::lm(log(above$discharge) ~ log(above$stage - start$c2))
      )
      start$a2 <- exp(line[[1]])
      start$b2 <- line[[2]]
    } else {
      if (k_start < c1) {
        stop("The starting breakpoint is below the starting value of `c1`")
      }
      start <- c(start, add_upper_start(
        above,
        k_start = k_start,
        a1 = start$a1,
        b1 = start$b1,
        c1 = c1,
        growing = combine == "growing"
      ))
    }
    if (variance$type != "prop") {
      # weights that are known, the reciprocals of the variances: one
      # weighted fit
      wts <- if (variance$type == "const") 1 else 1 / variance$values
      wts <- rep_len(wts, n)
      return(list(
        model = fit_nls(wts, start[estimated]),
        weights = wts,
        irls = NULL
      ))
    }
    # Weights that depend on the curve, the reciprocal of its square:
    # found by reweighting in rounds, from the curve the starting values
    # give.
    yp <- with(start, {
      if (combine == "replace") {
        ifelse(stage < k, a1 * (stage - c1)^b1, a2 * (stage - c2)^b2)
      } else {
        # "add" holds the lower power law at the breakpoint; "growing"
        # lets it rise
        lower_at <- if (combine == "add") pmin(stage, k) else stage
        a1 * (lower_at - c1)^b1 + ifelse(stage < k, 0, a2 * (stage - k)^b2)
      }
    })
    reweight_in_rounds(
      fit_nls,
      yp = yp,
      start = start[estimated],
      tol = variance$tol,
      maxiter = variance$maxiter
    )
  }

  # -- The search: a fit from each starting breakpoint, and the best kept.
  # Warnings from individual starts (unconverged reweighting, say) are
  # dropped here; the one that matters, for the fit kept, is reissued below.
  fits <- lapply(k_start, function(k) {
    tryCatch(suppressWarnings(fit_from(k)), error = function(e) e)
  })
  ok <- !vapply(fits, inherits, logical(1), what = "error")
  if (!any(ok)) {
    stop(
      "The two-segment fit failed from every starting breakpoint tried. ",
      "The gaugings may not show two segments: plot them, and consider ",
      "`rc_powerlaw()`. Otherwise give the fit less to estimate, with ",
      "`breakpoint` or `offset`, or tell it where to look, with ",
      "`breakpoint_start` or `breakpoint_range`. The first error was: ",
      conditionMessage(fits[[1]]),
      call. = FALSE
    )
  }
  loss <- k_found <- rep(NA_real_, length(fits))
  for (i in which(ok)) {
    model <- fits[[i]]$model
    loss[i] <- fit_loss(
      discharge,
      mu = as.numeric(stats::fitted(model)),
      w = fits[[i]]$weights,
      variance_type = variance$type
    )
    k_found[i] <- if (k_given) breakpoint else stats::coef(model)[["k"]]
  }
  # prefer fits whose reweighting converged, then the smallest loss
  converged <- vapply(
    fits,
    function(f) !inherits(f, "error") && !isFALSE(f$irls$converged),
    logical(1)
  )
  candidates <- if (any(converged)) which(converged) else which(ok)
  best <- fits[[candidates[which.min(loss[candidates])]]]
  if (isFALSE(best$irls$converged)) {
    warning(
      "Proportional weights did not converge in ", variance$maxiter,
      " rounds from any starting breakpoint; the fit may not be reliable. ",
      "Consider increasing `maxiter` in `var_prop()`.",
      call. = FALSE
    )
  }

  # -- The curve's parameters, by segment.
  model <- best$model
  estimate <- stats::coef(model)
  estimate[names(given)] <- unlist(given)
  a1 <- estimate[["a1"]]
  b1 <- estimate[["b1"]]
  c1 <- estimate[["c1"]]
  b2 <- estimate[["b2"]]
  k <- estimate[["k"]]
  curve_parameters <- if (combine == "replace") {
    c2 <- estimate[["c2"]]
    # a2 is not estimated: it is what makes the segments meet at k
    list(
      a = c(a1, a1 * (k - c1)^b1 / (k - c2)^b2),
      b = c(b1, b2),
      c = c(c1, c2),
      k = k
    )
  } else {
    # c2 is not estimated: the upper power law is measured from k
    list(a = c(a1, estimate[["a2"]]), b = c(b1, b2), c = c(c1, k), k = k)
  }
  structure(
    list(
      call = sys.call(),
      gaugings = tibble::as_tibble(gaugings),
      curve_parameters = curve_parameters,
      settings = settings,
      weights_used = best$weights,
      irls = best$irls,
      variance = variance,
      breakpoint_search = tibble::tibble(
        start = k_start,
        k = k_found,
        loss = loss
      ),
      rse = summary(model)$sigma,
      model = model
    ),
    class = c("rc_powerlaw2", "rating_curve")
  )
}


#' Starting values for the upper power law of the "add" and "growing" forms
#'
#' Removes the discharge the lower segment carries (at the breakpoint for
#' "add"; at each gauging's own stage for "growing", with `growing`), then
#' fits the remaining "excess" discharge against the depth above the
#' breakpoint, `stage - k_start`, as a straight line on the log-log scale.
#' Only gaugings strictly above the breakpoint with a positive excess can be
#' logged. If fewer than two remain, there is no line to fit, so the upper
#' power law starts from the lower one's values instead; these are only
#' starting values, which the fit then refines.
#'
#' @param above Gaugings at or above the starting breakpoint, with columns
#'   `discharge` and `stage`.
#' @param k_start The starting breakpoint.
#' @param a1,b1,c1 Starting values for the lower power law.
#' @param growing Whether the lower power law goes on rising above the
#'   breakpoint: `combine = "growing"`.
#' @return A list with elements `a2` and `b2`.
#' @noRd
add_upper_start <- function(above, k_start, a1, b1, c1, growing = FALSE) {
  lower_at <- if (growing) above$stage else k_start
  excess <- above$discharge - a1 * (lower_at - c1)^b1
  usable <- above$stage > k_start & excess > 0
  if (sum(usable) < 2) {
    return(list(a2 = a1, b2 = b1))
  }
  depth <- above$stage[usable] - k_start
  line <- unname(stats::coef(stats::lm(log(excess[usable]) ~ log(depth))))
  list(a2 = exp(line[1]), b2 = line[2])
}
