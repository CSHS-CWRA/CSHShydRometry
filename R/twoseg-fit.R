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
#' @param discharge <[`data-masking`][rlang::args_data_masking]> Discharge: a
#'   vector, or an expression evaluated in `data`, such as a column name.
#' @param stage <[`data-masking`][rlang::args_data_masking]> Stage: a vector,
#'   or an expression evaluated in `data`, such as a column name.
#' @param data Optional data frame in which `discharge` and `stage` are
#'   evaluated.
#' @param date Optionally, the date of each gauging: a vector of dates or
#'   date-times, or a column of `data`. It plays no part in the fit, and
#'   is kept with the gaugings, so that [plot_time()] can show residuals
#'   over time and [plot()][plot.rating_curve] can colour the gaugings by
#'   month.
#' @param na_action What to do with a gauging whose stage, discharge or
#'   `measurement_sd` is missing: `"error"` (the default) stops, and says
#'   how many there are; `"drop"` fits without them, and says so in a
#'   message.
#' @param measurement_sd <[`data-masking`][rlang::args_data_masking]> The
#'   standard deviation of the measurement error of each gauging's
#'   discharge, in the units of discharge: one value for every gauging or
#'   one for each. It may be an expression evaluated in `data`, such as a
#'   column name. With the default, 0, `variance` describes all of the
#'   scatter. See "Measurement uncertainty" in [variance].
#' @param ... Must be empty. Present so that every argument after it has
#'   to be named, which keeps calls readable and guards against
#'   positional mistakes.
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
  # -- 1. Inputs: tidy evaluation, checks, missing values ----
  # discharge and stage may use columns of `data`, or be vectors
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

  # error checks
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
  kfixed <- !is.null(breakpoint)
  if (kfixed && !(is.null(breakpoint_range) && is.null(breakpoint_start))) {
    stop(
      "`breakpoint` holds the breakpoint at a stage, which leaves nothing ",
      "to search for: give it without `breakpoint_range` and ",
      "`breakpoint_start`.",
      call. = FALSE
    )
  }
  checkmate::assert_number(offset, null.ok = TRUE, finite = TRUE)
  checkmate::assert_list(nls_control, names = "named")
  # the variance scheme, with the measurement uncertainties of the
  # gaugings that remain
  na_action <- rlang::arg_match(na_action)
  measurement_sd <- check_measurement_sd(measurement_sd, length(discharge))
  keep <- usable_gaugings(discharge, stage, measurement_sd, na_action)
  weighting <- resolve_variance(
    variance,
    keep = keep,
    fitter = "rc_powerlaw2",
    measurement_sd = measurement_sd
  )
  discharge <- discharge[keep]
  stage <- stage[keep]
  check_discharge(discharge)
  # Everything needed to refit these data from scratch. The bootstrap
  # resamples and refits, so it has to reproduce the original call exactly;
  # without this it would silently fall back on the argument defaults.
  settings <- list(
    combine = combine,
    breakpoint = breakpoint,
    breakpoint_range = breakpoint_range,
    breakpoint_start = breakpoint_start,
    variance = weighting,
    offset = offset,
    nls_control = nls_control
  )
  if (has_scatter(weighting)) {
    # Later rounds start from the breakpoint of the round before, not from
    # every starting breakpoint again: the variances change little from
    # round to round, and the search is the costly part. The last fit is
    # searched for in full again (see `fit_with_scatter()`), so that
    # `breakpoint_search` is the search under the final variances.
    warm <- function(fit) {
      if (kfixed) list() else list(breakpoint_start = fit$curve_parameters$k)
    }
    fit <- fit_with_scatter(
      rc_powerlaw2,
      discharge,
      stage,
      variance = weighting,
      settings = settings,
      warm = warm
    )
    return(fit)
  }
  wts_code <- weighting$type
  # the engine fits with weights, the reciprocals of the variances
  wts <- if (weighting$type == "spec") 1 / weighting$values
  # remove missing values, and check the number of observations
  qh <- drop_incomplete(discharge, stage)
  discharge <- qh$discharge
  stage <- qh$stage
  if (any(discharge == 0) && wts_code == "prop") {
    # the scatter vanishes with the flow: a gauging of no flow is exact
    return(fit_above_no_flow(rc_powerlaw2, discharge, stage, settings))
  }
  flowing <- discharge > 0
  if (!is.null(offset) && offset >= min(stage[flowing])) {
    stop(
      "`offset` must be below every gauged stage with flow.",
      call. = FALSE
    )
  }
  hsort <- sort(stage)
  n <- length(stage)
  if (n < 7) {
    stop(
      "A two-segment curve needs at least 7 gaugings: there ",
      if (n == 1) "is " else "are ", n, ".",
      call. = FALSE
    )
  }
  # -- 2. Breakpoint: search range and starting values ----
  # The search range (klwr, kupr) comes from breakpoint_range, or by
  # default keeps at least 3 observations in each segment (hsort[3] ..
  # hsort[n-2]). The starting values are those supplied, or a grid across
  # the search range.
  kstart <- if (kfixed) breakpoint else breakpoint_start
  if (kfixed) {
    # a given breakpoint enters the curve as a number (see the formula)
    klwr <- kupr <- breakpoint
  } else if (!is.null(breakpoint_range)) {
    # check the range, and any starting values, against the data
    if (
      breakpoint_range[1] <= hsort[3] || breakpoint_range[2] >= hsort[n - 2]
    ) {
      stop(
        "`breakpoint_range` must leave at least 3 gaugings in each segment.",
        call. = FALSE
      )
    }
    if (
      any(kstart < breakpoint_range[1]) || any(kstart > breakpoint_range[2])
    ) {
      stop(
        "`breakpoint_start` must lie within `breakpoint_range`.",
        call. = FALSE
      )
    }
    klwr <- breakpoint_range[1]
    kupr <- breakpoint_range[2]
  } else {
    klwr <- hsort[3] + 0.001
    kupr <- hsort[n - 2] - 0.001
    if (any(kstart < klwr) || any(kstart > kupr)) {
      stop(
        "`breakpoint_start` must leave at least 3 gaugings in each segment.",
        call. = FALSE
      )
    }
  }
  if (is.null(kstart)) {
    # 10 interior points of the search range
    kstart <- seq(klwr, kupr, length.out = 12L)[2:11]
  }

  # -- 4. Model formula ----
  # Model formula (see the header for the full derivation). The upper branch
  # of the replace form has no free a2: the leading coefficient
  # a1*(k - c1)^b1 / (k - c2)^b2 is exactly what makes the two branches equal
  # at stage = k, enforcing continuity through the `a` parameter. The lower
  # power law gives no flow at or below its offset.
  if (combine == "replace") {
    modform <- discharge ~ ifelse(
      stage < k,
      a1 * pmax(stage - c1, 0)^b1,
      (a1 * (k - c1)^b1 / (k - c2)^b2) * (stage - c2)^b2
    )
  } else if (combine == "add") {
    # Upper branch adds an extra power law to the low-flow discharge at k.
    modform <- discharge ~ ifelse(
      stage < k,
      a1 * pmax(stage - c1, 0)^b1,
      a1 * (k - c1)^b1 + a2 * (stage - k)^b2
    )
  } else {
    # "growing": both power laws carry flow above the breakpoint, the lower
    # one still rising with stage.
    modform <- discharge ~ ifelse(
      stage < k,
      a1 * pmax(stage - c1, 0)^b1,
      a1 * (stage - c1)^b1 + a2 * (stage - k)^b2
    )
  }

  # A given offset or breakpoint enters the curve as a number, not a
  # parameter. Held by equal bounds instead, it would still count as
  # estimated in the standard errors and the degrees of freedom.
  given <- list(c1 = offset, k = breakpoint)
  given <- given[!vapply(given, is.null, logical(1))]
  if (length(given)) {
    modform <- stats::as.formula(do.call(substitute, list(modform, given)))
  }

  if (wts_code == "const") {
    wts <- rep(1, length(discharge))
  }
  if (wts_code != "prop") {
    checkmate::assert_numeric(wts, len = length(discharge), .var.name = "wts")
  }

  # Steps 3, 5 and 6 depend on the starting breakpoint, so they are wrapped
  # up to be repeated for each one.
  fit_from <- function(kstart) {
    # -- 3. Starting values, from a log-log fit to each segment ----
    # Starting values for the nls fit. Split the data at kstart and fit each
    # segment separately as a straight line on the log-log scale, since
    # log(discharge) = log(a) + b*log(stage - c) is linear in log(a) and b once c is fixed.
    # Only gaugings with flow can be logged.
    qh1 <- subset(qh, stage < kstart & discharge > 0) # low-flow segment
    qh2 <- subset(qh, stage >= kstart & discharge > 0) # high-flow segment

    # Lower segment: pick c1 just below the smallest stage so that (stage - c1) > 0,
    # then read a1, b1 off the log-log linear fit.
    c1start <- if (is.null(offset)) {
      min(qh1$stage) - 0.1 * (max(qh1$stage) - min(qh1$stage))
    } else {
      offset
    }
    lm_mod <- stats::lm(log(qh1$discharge) ~ log(qh1$stage - c1start))
    pars_1 <- as.numeric(stats::coefficients(lm_mod))
    a1start <- exp(pars_1[1])
    b1start <- pars_1[2]

    # Upper segment: starting values depend on how the segments are joined.
    if (combine == "replace") {
      # Independent power law on the upper data; offset c2 placed between c1 and k.
      c2start <- 0.5 * (kstart + c1start)
      lm_mod <- stats::lm(log(qh2$discharge) ~ log(qh2$stage - c2start))
      pars_2 <- as.numeric(stats::coefficients(lm_mod))
      a2start <- exp(pars_2[1])
      b2start <- pars_2[2]
    } else {
      if (kstart < c1start) {
        stop("The starting breakpoint is below the starting value of `c1`")
      }
      start_2 <- add_upper_start(
        qh2,
        kstart = kstart,
        a1 = a1start,
        b1 = b1start,
        c1 = c1start,
        growing = combine == "growing"
      )
      a2start <- start_2[["a2"]]
      b2start <- start_2[["b2"]]
    }

    # -- 5. Assemble start values and bounds for the port algorithm ----
    # starting values and bounds for nls arguments
    if (combine == "replace") {
      start_list <- list(
        a1 = a1start,
        b1 = b1start,
        c1 = c1start,
        b2 = b2start,
        c2 = c2start,
        k = kstart
      )
      lwr_list <- list(
        a1 = 0,
        b1 = 0,
        c1 = -Inf,
        b2 = 0,
        c2 = -Inf,
        k = klwr
      )
      upr_list <- list(
        a1 = Inf,
        b1 = 4,
        c1 = min(stage[flowing]) - 0.001,
        b2 = 4,
        c2 = max(stage),
        k = kupr
      )
    } else {
      start_list <- list(
        a1 = a1start,
        b1 = b1start,
        c1 = c1start,
        a2 = a2start,
        b2 = b2start,
        k = kstart
      )
      lwr_list <- list(
        a1 = 0,
        b1 = 0,
        c1 = -Inf,
        a2 = 0,
        b2 = 0,
        k = klwr
      )
      upr_list <- list(
        a1 = Inf,
        b1 = 4,
        c1 = min(stage[flowing]) - 0.001,
        a2 = Inf,
        b2 = 4,
        k = kupr
      )
    }
    for (name in names(given)) {
      start_list[[name]] <- lwr_list[[name]] <- upr_list[[name]] <- NULL
    }
    # -- 6. Fit: one pass for fixed weights, IRLS for "prop" ----
    # Fit the model. Two paths: a single nls fit when the weights are known up
    # front ("const" or user-supplied "spec"), or an iteratively reweighted loop
    # when the weights depend on the fitted values ("prop").
    #
    # Path 1: fixed weights (OLS if wts_code == "const", else the supplied wts).
    if (wts_code != "prop") {
      mod_nls <- stats::nls(
        formula = modform,
        data = data.frame(discharge, stage),
        weights = wts,
        start = start_list,
        lower = unlist(lwr_list),
        upper = unlist(upr_list),
        control = nls_control,
        algorithm = "port"
      )
      # Path 2: proportional weights (constant coefficient of variation). The
      # weights 1/fitted^2 depend on the (unknown) fitted discharge, so we iterate:
      # fit -> recompute weights from the new fitted values -> refit, stopping when
      # the fitted discharges change by less than tol (or after maxiter). The
      # initial weights use the log-log starting-value curve.
    } else if (wts_code == "prop") {
      if (combine == "replace") {
        yp <- ifelse(
          stage < kstart,
          a1start * (stage - c1start)^b1start,
          a2start * (stage - c2start)^b2start
        )
      } else {
        # "add" holds the lower power law at the breakpoint; "growing"
        # lets it rise
        lower_at <- if (combine == "add") pmin(stage, kstart) else stage
        yp <- a1start * (lower_at - c1start)^b1start +
          ifelse(stage < kstart, 0, a2start * (stage - kstart)^b2start)
      }
      fit_fun <- function(wts, start) {
        stats::nls(
          formula = modform,
          data = data.frame(discharge, stage, wts),
          weights = wts,
          start = start,
          lower = unlist(lwr_list),
          upper = unlist(upr_list),
          control = nls_control,
          algorithm = "port"
        )
      }
      res <- reweight_in_rounds(
        fit_fun,
        yp = yp,
        start = start_list,
        tol = weighting$tol,
        maxiter = weighting$maxiter
      )
      return(res)
    }
    list(model = mod_nls, weights = wts, irls = NULL)
  }

  # -- 7. Try each starting breakpoint, and keep the best fit ----
  # Warnings from individual starts (unconverged reweighting, say) are
  # dropped here; the one that matters, for the fit kept, is reissued below.
  fits <- lapply(kstart, function(ks) {
    tryCatch(suppressWarnings(fit_from(ks)), error = function(e) e)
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
  loss <- rep(NA_real_, length(fits))
  k_hat <- rep(NA_real_, length(fits))
  for (i in which(ok)) {
    mu <- as.numeric(stats::fitted(fits[[i]]$model))
    loss[i] <- fit_loss(discharge, mu, wts, wts_code)
    k_hat[i] <- if (kfixed) breakpoint else stats::coef(fits[[i]]$model)[["k"]]
  }
  breakpoint_search <- tibble::tibble(start = kstart, k = k_hat, loss = loss)
  # prefer fits whose reweighting converged, then the smallest loss
  converged <- vapply(
    fits,
    function(f) !inherits(f, "error") && !isFALSE(f$irls$converged),
    logical(1)
  )
  candidates <- if (any(converged)) which(converged) else which(ok)
  best <- candidates[which.min(loss[candidates])]
  mod_nls <- fits[[best]]$model
  wts <- fits[[best]]$weights
  irls <- fits[[best]]$irls
  if (isFALSE(irls$converged)) {
    warning(
      "Proportional weights did not converge in ", weighting$maxiter, " rounds ",
      "from any starting breakpoint; the fit may not be reliable. ",
      "Consider increasing `maxiter` in `var_prop()`.",
      call. = FALSE
    )
  }
  qh <- tibble::as_tibble(qh)
  mod_sum <- summary(mod_nls)
  th <- stats::coef(mod_nls)
  th[names(given)] <- unlist(given)
  pars <- if (combine == "replace") {
    list(
      # a2 is not estimated: it is what makes the segments meet at k
      a = c(
        th[["a1"]],
        th[["a1"]] * (th[["k"]] - th[["c1"]])^th[["b1"]] /
          (th[["k"]] - th[["c2"]])^th[["b2"]]
      ),
      b = unname(th[c("b1", "b2")]),
      c = unname(th[c("c1", "c2")]),
      k = th[["k"]]
    )
  } else {
    list(
      a = unname(th[c("a1", "a2")]),
      b = unname(th[c("b1", "b2")]),
      # c2 is not estimated: the upper power law is measured from k
      c = c(th[["c1"]], th[["k"]]),
      k = th[["k"]]
    )
  }
  outlist <- list(
    call = sys.call(),
    gaugings = qh,
    curve_parameters = pars,
    settings = settings,
    weights_used = wts,
    irls = irls,
    variance = weighting,
    breakpoint_search = breakpoint_search,
    rse = mod_sum$sigma,
    model = mod_nls
  )
  structure(outlist, class = c("rc_powerlaw2", "rating_curve"))
}


#' Starting values for the upper power law of the "add" and "growing" forms
#'
#' Removes the discharge the lower segment carries (at the breakpoint for
#' "add"; at each gauging's own stage for "growing", with `growing`), then
#' fits the remaining "excess" discharge against the depth above the
#' breakpoint, `stage - kstart`, as a straight line on the log-log scale.
#' Only gaugings strictly above the breakpoint with a positive excess can be
#' logged. If fewer than two remain, there is no line to fit, so the upper
#' power law starts from the lower one's values instead; these are only
#' starting values, which the fit then refines.
#'
#' @param qh2 Gaugings at or above the starting breakpoint, with columns
#'   `discharge` and `stage`.
#' @param kstart The starting breakpoint.
#' @param a1,b1,c1 Starting values for the lower power law.
#' @return A list with elements `a2` and `b2`.
#' @noRd
add_upper_start <- function(qh2, kstart, a1, b1, c1, growing = FALSE) {
  lower_at <- if (growing) qh2$stage else kstart
  excess <- qh2$discharge - a1 * (lower_at - c1)^b1
  usable <- qh2$stage > kstart & excess > 0
  if (sum(usable) < 2) {
    return(list(a2 = a1, b2 = b1))
  }
  depth <- qh2$stage[usable] - kstart
  line <- stats::lm(log(excess[usable]) ~ log(depth))
  coefs <- unname(stats::coef(line))
  list(a2 = exp(coefs[1]), b2 = coefs[2])
}
