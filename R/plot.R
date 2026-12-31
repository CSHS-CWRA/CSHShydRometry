# Plots of a fit: the curve or its residuals against stage, residuals
# against time, a normal quantile plot, and a Bayesian fit's draws.

# -- The plots ---------------------------------------------------------------

#' Plot a rating curve or its residuals
#'
#' Draws the gaugings and the fitted curve, with stage on the vertical
#' axis, or the residuals against stage. Confidence and prediction limits
#' are added where a level is given. Plots are in base graphics.
#'
#' The gaugings are drawn in the order of `x$gaugings`, which is the order
#' of the data the curve was fitted to (less any rows with a missing stage
#' or discharge). So a vector with one value per gauging, such as a colour
#' for each, can be given in `...`. Add to the plot afterwards with
#' [graphics::points()], [graphics::lines()] and [graphics::legend()].
#'
#' A residual plot shows `residuals(x, type = what)` against stage, with a
#' line at zero. Its limits are those of the curve, as residuals: where the
#' gaugings would lie if they sat on the limits. About 95% of the gaugings
#' should be inside 95% prediction limits, at every stage; if they are not,
#' the fit's variance scheme does not describe the scatter.
#'
#' The curve and its limits are drawn over the gauged range of stage. To
#' draw them further, add lines from [rating_table()].
#'
#' New gaugings, given as `new_stage` and `new_discharge`, are drawn as
#' filled triangles, to check them against the curve: see "New gaugings" in
#' [residuals()]. The curve and its limits are then drawn as far as the new
#' gaugings reach. In a residual plot they are residuals of the same type
#' as the fitted gaugings, with scaled residuals divided by the scatter of
#' a gauging at that stage, so that they compare with the limits drawn.
#' That scatter includes each new gauging's `new_measurement_sd`.
#'
#' @section Measurement uncertainty:
#' The limits drawn never include measurement uncertainty: it belongs to
#' a gauging, not to a stage, so there is no band to draw for it. Where
#' the fit was given the `measurement_sd` of its gaugings, the prediction
#' limits are therefore for the true discharge, and a gauging can lie
#' outside them by its own measurement error; a note says so. For limits
#' that allow for a gauging's uncertainty, use
#' [predict()][predict.rating_curve] with `new_measurement_sd`, and to
#' check gaugings against them, [residuals()] with `type = "percentile"`.
#'
#' @section Hints:
#' A residual plot carries a line or two of small text along the bottom,
#' inside the plot, saying what to look for. Room is left for it below the
#' points, unless `ylim` is given. It depends on the type of residual and on the fit's variance
#' scheme. Turn it off with `hint = FALSE`.
#'
#' | `what` | Variance scheme | Hint |
#' |---|---|---|
#' | `"scaled"` | any | A band of even width about zero supports your variance model. |
#' | `"difference"` | constant | A megaphone shape suggests a non-constant variance model. |
#' | `"difference"` | proportional, power or linear, or a fit on the log scale | A megaphone shape is expected under your variance model. |
#' | `"difference"` | any, where the fit was given `measurement_sd` | The spread follows the uncertainties you gave; check the scaled plot. |
#' | `"percent"` | proportional, or a fit on the log scale | A band of even width about zero is expected under your variance model. |
#' | `"percent"` | any other | A band of even width about zero suggests a proportional variance model. |
#'
#' The scaled residuals are the check of the variance scheme: whatever the
#' scheme, they should spread evenly. The other two show the scatter in
#' units that are easier to read, in which an even spread is right only
#' under some schemes. The plot of the curve has no hint.
#'
#' @section Dates:
#' Where the fit was given the `date` of each gauging, the gaugings can
#' be coloured by the time of year. For the residuals in date order, to
#' look for a shift in the rating, see [plot_time()].
#'
#' `colour_by` fills each gauging with the colour of its month, in any of
#' the plots, to show a seasonal pattern such as ice or weed growth. The
#' twelve colours are evenly spaced around the colour wheel, so that
#' neighbouring months have neighbouring colours and December sits beside
#' January. With `"half-month"`, gaugings made up to the 15th also have a
#' black ring, and later ones a grey ring. Legends are added, with room
#' left for them above the residuals unless `ylim` is given. The scheme is
#' Paul Whitfield's. A gauging with no date is not filled.
#'
#' @param x A rating curve fit.
#' @param ... Passed to [graphics::plot()] for the gaugings, such as `col`,
#'   `pch`, `main` or `xlim`.
#' @param what What to plot: `"curve"` (the default) for the gaugings and
#'   the fitted curve, or a type of residual, as in [residuals()]:
#'   `"difference"`, `"scaled"` or `"percent"`.
#' @param conflev,predlev The level of the confidence limits and of the
#'   prediction limits to draw, such as `0.95`, or `NULL` (the default) for
#'   none; see [predict()]. Confidence limits are dashed and prediction
#'   limits dotted, and a legend says which is which.
#' @param new_stage,new_discharge
#'   <[`data-masking`][rlang::args_data_masking]> The stage and discharge
#'   of gaugings the curve was not fitted to, to draw as well: vectors, or
#'   expressions evaluated in `new_data`, such as column names.
#' @param new_data Optional data frame in which `new_stage`,
#'   `new_discharge` and `new_measurement_sd` are evaluated.
#' @param new_measurement_sd <[`data-masking`][rlang::args_data_masking]>
#'   The standard deviation of the measurement error of each new
#'   gauging's discharge: one value for every new gauging, or one for
#'   each. The default, 0, adds none. It is used by the scaled residuals
#'   of the new gaugings only.
#' @param colour_by `"month"` or `"half-month"` to colour the gaugings by
#'   the time of year, or `NULL` (the default) for none; see "Dates".
#' @param hint Whether to write what to look for along the bottom of a
#'   residual plot; see "Hints".
#' @return `x`, invisibly. Called to draw the plot.
#' @seealso [plot_time()] for the residuals over time,
#'   [qqnorm()][qqnorm.rating_curve] for their distribution, and
#'   [plot_trace()] for the sampler of a Bayesian fit.
#' @examples
#' fit <- rc_powerlaw(discharge, stage, data = thompson)
#' plot(fit)
#'
#' # With limits, and the gaugings styled
#' plot(fit, conflev = 0.95, predlev = 0.95, col = "grey40")
#'
#' # Each gauging's departure from the curve, in percent
#' plot(fit, what = "percent", predlev = 0.95)
#'
#' # Residuals in standard deviations, to check the variance scheme
#' plot(fit, what = "scaled", predlev = 0.95)
#'
#' # Checking later gaugings against a curve fitted to earlier ones
#' early <- subset(thompson, date < as.Date("2015-01-01"))
#' late <- subset(thompson, date >= as.Date("2015-01-01"))
#' fit_early <- rc_powerlaw(
#'   discharge,
#'   stage,
#'   data = early,
#'   variance = "prop"
#' )
#' plot(
#'   fit_early,
#'   what = "percent",
#'   predlev = 0.95,
#'   new_data = late,
#'   new_stage = stage,
#'   new_discharge = discharge
#' )
#'
#' # Recommended where the gaugings have dates: give them to the fit
#' fit <- rc_powerlaw(
#'   discharge,
#'   stage,
#'   data = thompson,
#'   date = date,
#'   variance = "prop"
#' )
#'
#' # Residuals against stage, with the season of each gauging
#' plot(fit, what = "scaled", colour_by = "month")
#'
#' # The curve, with the gaugings coloured by month and ringed by the
#' # half of the month
#' plot(fit, colour_by = "half-month")
#' @export
plot.rating_curve <- function(
  x,
  ...,
  what = c("curve", "difference", "scaled", "percent"),
  conflev = NULL,
  predlev = NULL,
  new_data = NULL,
  new_stage = NULL,
  new_discharge = NULL,
  new_measurement_sd = 0,
  colour_by = NULL,
  hint = TRUE
) {
  what <- rlang::arg_match(what)
  if (!is.null(colour_by)) {
    colour_by <- rlang::arg_match(colour_by, c("month", "half-month"))
  }
  checkmate::assert_flag(hint)
  new_stage <- in_new_data(rlang::enquo(new_stage), new_data)
  new_discharge <- in_new_data(rlang::enquo(new_discharge), new_data)
  new_measurement_sd <- in_new_data(
    rlang::enquo(new_measurement_sd),
    new_data
  )
  if (is.null(new_stage) != is.null(new_discharge)) {
    stop(
      "`new_stage` and `new_discharge` must be given together.",
      call. = FALSE
    )
  }
  checkmate::assert_numeric(new_stage, finite = TRUE, null.ok = TRUE)
  checkmate::assert_numeric(
    new_discharge,
    len = length(new_stage),
    null.ok = TRUE
  )
  has_new <- !is.null(new_stage)
  curve <- what == "curve"
  gaugings <- x$gaugings
  args <- list(...)
  coloured <- !is.null(colour_by)
  if (coloured && is.null(gaugings[["date"]])) {
    stop(
      "This fit has no dates. Give `date` when fitting the curve.",
      call. = FALSE
    )
  }
  if (!is.null(predlev) && identical(x$variance$type, "sum")) {
    message(
      "Note: the prediction limits are for the true discharge. They leave ",
      "out measurement uncertainty, so a gauging can lie outside them by ",
      "its own."
    )
  }
  # The curve and its limits, over the gaugings and any new ones.
  stages <- range(gaugings$stage, new_stage, na.rm = TRUE)
  lines <- stats::predict(
    x,
    new_stage = seq(stages[1], stages[2], length.out = 200),
    conflev = conflev,
    predlev = predlev
  )
  # every other column is a line to draw
  lines$extrapolated <- NULL
  if (curve) {
    points <- list(x = gaugings$discharge, y = gaugings$stage)
    new_points <- list(x = new_discharge, y = new_stage)
    labels <- c(xlab = "Discharge", ylab = "Stage")
  } else {
    # Limits and new gaugings become residuals as the fitted gaugings do:
    # scaled by the scatter of a gauging at that stage.
    lines[-1] <- lapply(
      lines[-1],
      residual_of,
      object = x,
      fit = lines$fit,
      type = what,
      sd = if (what == "scaled") spread_at(x, lines$stage)$scatter
    )
    points <- list(x = gaugings$stage, y = stats::residuals(x, type = what))
    new_points <- list(x = new_stage, y = NULL)
    if (has_new) {
      new_points$y <- residual_of(
        x,
        discharge = new_discharge,
        fit = stats::predict(x, new_stage = new_stage)$fit,
        type = what,
        sd = if (what == "scaled") {
          spread_at(x, new_stage, new_measurement_sd)$scatter
        }
      )
    }
    labels <- c(xlab = "Stage", ylab = residual_label(x, what))
  }
  # A fit may not give the limits asked for; predict() says so.
  limits <- setdiff(names(lines), c("stage", "fit"))
  limits <- limits[
    !vapply(lines[limits], function(v) all(is.na(v)), logical(1))
  ]
  has_ci <- "ci_lwr" %in% limits
  has_pi <- "pi_lwr" %in% limits
  has_legend <- length(limits) > 0 || has_new
  for (lab in names(labels)) {
    if (is.null(args[[lab]])) {
      args[[lab]] <- labels[[lab]]
    }
  }
  # Make room for the limits and the new gaugings, and in a residual plot
  # for the legend above them.
  shown <- list(
    x = c(points$x, new_points$x, if (curve) unlist(lines[limits])),
    y = c(points$y, new_points$y, if (!curve) unlist(lines[limits]))
  )
  for (axis in c("x", "y")) {
    lim <- paste0(axis, "lim")
    if (!is.null(args[[lim]])) {
      next
    }
    values <- shown[[axis]][is.finite(shown[[axis]])]
    if (grepl(axis, c(args[["log"]], "")[1])) {
      # log axes are not promoted, but R's own plot() takes them
      values <- values[values > 0]
    }
    args[[lim]] <- range(values)
    if (axis == "y" && !curve) {
      # room for the legend above the points, and the hint below them
      span <- diff(args[[lim]])
      above <- 0.15 * has_legend +
        0.18 * coloured +
        0.07 * identical(colour_by, "half-month")
      args[[lim]] <- args[[lim]] + span * c(-0.15 * hint, above)
    }
  }
  if (coloured) {
    style <- month_style(gaugings$date, colour_by)
    args$pch <- 21
    args$bg <- style$fill
    args$col <- style$ring
    if (is.null(args$lwd)) args$lwd <- 1.5
  }
  do.call(graphics::plot, c(points, args))
  draw <- function(column, ...) {
    if (curve) {
      graphics::lines(lines[[column]], lines$stage, ...)
    } else {
      graphics::lines(lines$stage, lines[[column]], ...)
    }
  }
  if (curve) {
    draw("fit", lwd = 2)
  } else {
    graphics::abline(h = 0, col = "grey")
    if (hint) draw_hint(residual_hint(x, what))
  }
  for (limit in limits) {
    draw(limit, lty = if (startsWith(limit, "ci")) 2 else 3)
  }
  if (has_new) {
    graphics::points(new_points$x, new_points$y, pch = 17)
  }
  if (coloured) month_legend(colour_by, curve, below = has_legend)
  if (has_legend) {
    entries <- rbind(
      if (curve) list("Fitted curve", 1, 2, NA),
      if (has_ci) list(paste0(100 * conflev, "% confidence limits"), 2, 1, NA),
      if (has_pi) list(paste0(100 * predlev, "% prediction limits"), 3, 1, NA),
      if (has_new) list("New gaugings", NA, NA, 17)
    )
    graphics::legend(
      if (curve) "bottomright" else "top",
      legend = unlist(entries[, 1]),
      lty = unlist(entries[, 2]),
      lwd = unlist(entries[, 3]),
      pch = unlist(entries[, 4]),
      horiz = !curve,
      bty = "n"
    )
  }
  invisible(x)
}


#' Normal QQ plot of a rating curve's residuals
#'
#' Checks the distribution a fit assumes for the scatter of the gaugings
#' about the curve. The confidence and prediction limits depend on it, the
#' prediction limits most of all.
#'
#' The plot is of the scaled residuals, `residuals(y, type = "scaled")`,
#' against the quantiles of a standard normal distribution. Every fit
#' assumes that the scatter is normal with the standard deviation its
#' variance scheme gives at each stage (on the log scale for
#' [rc_powerlaw_log()]), so the scaled residuals should be standard normal,
#' and the points should follow the line drawn: the one through zero with
#' slope 1.
#'
#' That line is fixed. [stats::qqline()] instead draws a line through the
#' quartiles of the points, which follows them even where their spread is
#' wrong. Points that are steeper than the line drawn here are more
#' spread out than the variance scheme says, and points that curve away
#' from it at the ends have heavier or lighter tails than a normal
#' distribution.
#'
#' @param y A rating curve fit.
#' @param ... Passed to [stats::qqnorm()] for the points, such as `col`,
#'   `pch` or `main`.
#' @param hint Whether to write what to look for along the bottom of the
#'   plot: "Check that the points lie close to the line.".
#' @return A list with elements `x`, the normal quantiles, and `y`, the
#'   scaled residuals, invisibly, as [stats::qqnorm()] returns.
#' @seealso [plot()][plot.rating_curve] for the curve and the residuals
#'   against stage, [plot_time()] for the residuals over time, and
#'   [plot_trace()] for the sampler of a Bayesian fit.
#' @examples
#' fit <- rc_powerlaw(discharge, stage, data = thompson)
#' qqnorm(fit)
#'
#' # With constant variance, which does not suit these gaugings
#' qqnorm(rc_powerlaw(discharge, stage, data = thompson, variance = "const"))
#' @importFrom stats qqnorm
#' @export
qqnorm.rating_curve <- function(y, ..., hint = TRUE) {
  checkmate::assert_flag(hint)
  args <- list(...)
  if (is.null(args[["ylab"]])) {
    args[["ylab"]] <- "Scaled residual"
  }
  scaled <- stats::residuals(y, type = "scaled")
  out <- do.call(stats::qqnorm, c(list(scaled), args))
  if (!isFALSE(args[["plot.it"]])) {
    graphics::abline(0, 1)
    if (hint) draw_hint("Check that the points lie close to the line.")
  }
  invisible(out)
}


#' Plot a rating curve's residuals over time
#'
#' Draws the residuals in date order, to see whether the rating has
#' shifted. A rating curve describes the river while its channel stays
#' the same; after a shift, the gaugings sit to one side of zero.
#'
#' The fit must have been given the `date` of each gauging. Gaugings can
#' be coloured by month, as in [plot()][plot.rating_curve], which helps
#' to tell a seasonal pattern from a shift. Limits are not drawn: they
#' depend on stage, so each gauging would have its own.
#'
#' @param x A rating curve fit that was given `date`.
#' @param ... Passed to [graphics::plot()] for the gaugings, such as
#'   `main` or `ylim`.
#' @param what The type of residual, as in [residuals()]: `"scaled"` (the
#'   default), `"difference"` or `"percent"`.
#' @param colour_by `"month"` or `"half-month"` to colour the gaugings by
#'   the time of year, or `NULL` (the default) for none; see "Dates" in
#'   [plot()][plot.rating_curve].
#' @param new_stage,new_discharge,new_date
#'   <[`data-masking`][rlang::args_data_masking]> The stage, discharge
#'   and date of gaugings the curve was not fitted to, to draw as well,
#'   as triangles: vectors, or expressions evaluated in `new_data`, such
#'   as column names. Their residuals are those of "New gaugings" in
#'   [residuals()].
#' @param new_data Optional data frame in which the arguments about new
#'   gaugings are evaluated.
#' @param new_measurement_sd <[`data-masking`][rlang::args_data_masking]>
#'   The standard deviation of the measurement error of each new
#'   gauging's discharge; see [residuals()]. The default, 0, adds none.
#' @param hint Whether to write what to look for along the bottom of the
#'   plot: "A drift or a step over time suggests the rating has
#'   shifted.".
#' @return `x`, invisibly. Called to draw the plot.
#' @seealso [plot()][plot.rating_curve] for the curve and the residuals
#'   against stage, [qqnorm()][qqnorm.rating_curve] for their
#'   distribution, and [plot_trace()] for the sampler of a Bayesian fit.
#' @examples
#' fit <- rc_powerlaw(
#'   discharge,
#'   stage,
#'   data = thompson,
#'   date = date,
#'   variance = "prop"
#' )
#' plot_time(fit)
#'
#' # With the season of each gauging
#' plot_time(fit, colour_by = "month")
#'
#' # Departures in percent, with a smooth line through them
#' plot_time(fit, what = "percent")
#' lines(lowess(thompson$date, residuals(fit, type = "percent"), f = 0.3))
#' @export
plot_time <- function(
  x,
  ...,
  what = c("scaled", "difference", "percent"),
  colour_by = NULL,
  new_data = NULL,
  new_stage = NULL,
  new_discharge = NULL,
  new_date = NULL,
  new_measurement_sd = 0,
  hint = TRUE
) {
  checkmate::assert_class(x, "rating_curve")
  what <- rlang::arg_match(what)
  if (!is.null(colour_by)) {
    colour_by <- rlang::arg_match(colour_by, c("month", "half-month"))
  }
  checkmate::assert_flag(hint)
  new_stage <- in_new_data(rlang::enquo(new_stage), new_data)
  new_discharge <- in_new_data(rlang::enquo(new_discharge), new_data)
  new_date <- in_new_data(rlang::enquo(new_date), new_data)
  new_measurement_sd <- in_new_data(
    rlang::enquo(new_measurement_sd),
    new_data
  )
  date <- x$gaugings[["date"]]
  if (is.null(date)) {
    stop(
      "This fit has no dates. Give `date` when fitting the curve.",
      call. = FALSE
    )
  }
  given <- !c(is.null(new_stage), is.null(new_discharge), is.null(new_date))
  if (any(given) && !all(given)) {
    stop(
      "`new_stage`, `new_discharge` and `new_date` must be given together.",
      call. = FALSE
    )
  }
  has_new <- all(given)
  coloured <- !is.null(colour_by)
  halves <- identical(colour_by, "half-month")
  resid <- stats::residuals(x, type = what)
  new_resid <- NULL
  if (has_new) {
    check_dates(new_date, length(new_stage), "new_date")
    new_resid <- stats::residuals(
      x,
      type = what,
      new_stage = new_stage,
      new_discharge = new_discharge,
      new_measurement_sd = new_measurement_sd
    )
  }
  args <- list(...)
  if (is.null(args$xlab)) args$xlab <- "Date"
  if (is.null(args$ylab)) args$ylab <- residual_label(x, what)
  if (is.null(args$xlim)) args$xlim <- range(date, new_date, na.rm = TRUE)
  if (is.null(args$ylim)) {
    # room for the legends above the points, and the hint below them
    lim <- range(resid, new_resid, finite = TRUE)
    above <- 0.15 * has_new + 0.18 * coloured + 0.07 * halves
    args$ylim <- lim + diff(lim) * c(-0.15 * hint, above)
  }
  style <- list(fill = NA, ring = "black")
  new_style <- style
  if (coloured) {
    style <- month_style(date, colour_by)
    if (has_new) new_style <- month_style(new_date, colour_by)
    args$pch <- 21
    args$bg <- style$fill
    args$col <- style$ring
    if (is.null(args$lwd)) args$lwd <- 1.5
  }
  do.call(graphics::plot, c(list(x = date, y = resid), args))
  graphics::abline(h = 0, col = "grey")
  if (hint) {
    draw_hint("A drift or a step over time suggests the rating has shifted.")
  }
  if (has_new) {
    graphics::points(
      new_date,
      new_resid,
      pch = if (coloured) 24 else 17,
      bg = new_style$fill,
      col = new_style$ring,
      lwd = 1.5
    )
    graphics::legend("top", "New gaugings", pch = 17, bty = "n")
  }
  if (coloured) month_legend(colour_by, curve = FALSE, below = has_new)
  invisible(x)
}


#' Plot the sampler's draws of a Bayesian fit
#'
#' Draws each parameter's draws in the order they were sampled, to see
#' whether the sampler settled. A Bayesian fit is only as good as its
#' sampling: where the sampler has not settled, the estimates and limits
#' are not to be relied on.
#'
#' There is a panel for each parameter that was sampled, and in it a line
#' for each of the sampler's four runs, in its own colour. A sampler that
#' has settled gives a fuzzy caterpillar: every line oscillates quickly
#' about the same constant value, and the colours lie over one another.
#' Trouble looks like a line that drifts or climbs, one that stays flat
#' for long stretches, or colours that sit at different levels.
#'
#' The fit checks this itself, and warns if the sampler did not settle;
#' see "What to check" in [rc_powerlaw_bayes()]. The plot shows which
#' parameter is at fault, and how. The usual cure is priors that say
#' what is known of the river's controls; see [controls].
#'
#' The scatter's parameters are among them: `sd`, `scale` or `intercept`
#' and `scale`, by the variance scheme; see [rc_powerlaw_bayes()].
#'
#' @param x A Bayesian fit, from [rc_powerlaw_bayes()] or
#'   [rc_powerlaw2_bayes()].
#' @param ... Must be empty.
#' @param hint Whether to write what to look for along the bottom of the
#'   figure: "Look for a fuzzy caterpillar: a time series that oscillates
#'   around a constant value, the same in every colour.".
#' @return `x`, invisibly. Called to draw the plot.
#' @seealso [plot()][plot.rating_curve] for the curve and the residuals
#'   against stage, [plot_time()] for the residuals over time, and
#'   [qqnorm()][qqnorm.rating_curve] for their distribution.
#' @examples
#' # Not run: this needs BaM, which `install_bam()` installs.
#' \dontrun{
#' sauze <- sauze()
#' riffle <- control_generic(
#'   activation = prior_uniform(-1.5, 0),
#'   coefficient = prior_lognormal(log(50), 1),
#'   exponent = prior_normal(1.5, 0.05)
#' )
#' channel <- control_generic(
#'   activation = prior_normal(1, 1),
#'   coefficient = prior_lognormal(log(100), 1),
#'   exponent = prior_normal(1.67, 0.05)
#' )
#' fit <- rc_powerlaw2_bayes(
#'   discharge,
#'   stage,
#'   data = sauze,
#'   measurement_sd = uncertainty_sd,
#'   variance = var_linear(),
#'   control_lower = riffle,
#'   control_upper = channel
#' )
#' plot_trace(fit)
#' }
#' @export
plot_trace <- function(x, ..., hint = TRUE) {
  rlang::check_dots_empty()
  checkmate::assert_flag(hint)
  if (!inherits(x, "rc_bayes")) {
    stop(
      "`plot_trace()` is for Bayesian fits, from `rc_powerlaw_bayes()` or ",
      "`rc_powerlaw2_bayes()`: only they are sampled.",
      call. = FALSE
    )
  }
  parameters <- x$diagnostics$parameter
  by_chain <- split(x$draws[parameters], x$draws$chain)
  shortest <- min(vapply(by_chain, nrow, integer(1)))
  # blue, vermillion, green and purple, told apart by most colour vision
  colours <- grDevices::palette.colors(8, "Okabe-Ito")[c(6, 7, 4, 8)]
  old <- graphics::par(
    mfrow = grDevices::n2mfrow(length(parameters)),
    mar = c(3, 3, 2, 1),
    mgp = c(1.8, 0.6, 0)
  )
  on.exit(graphics::par(old))
  if (hint) {
    # the hint is written at 0.8 of the usual size. mtext() takes that as
    # it is; widths and the margin's lines are multiples of the smaller
    # size a figure of many panels is drawn at.
    cex <- 0.8 / graphics::par("cex")
    across <- 0.9 * graphics::par("din")[1] /
      graphics::strwidth("x", units = "inches", cex = cex)
    text <- paste(
      "Look for a fuzzy caterpillar: a time series that oscillates around",
      "a constant value, the same in every colour."
    )
    text <- strwrap(text, width = across)
    old <- c(old, graphics::par(oma = c(length(text) * cex + 1.2, 0, 0, 0)))
  }
  for (name in parameters) {
    graphics::matplot(
      vapply(
        by_chain,
        function(chain) utils::tail(chain[[name]], shortest),
        numeric(shortest)
      ),
      type = "l",
      lty = 1,
      col = colours,
      xlab = "Draw",
      ylab = "",
      main = name
    )
  }
  if (hint) {
    graphics::mtext(
      text,
      side = 1,
      outer = TRUE,
      line = 0.5 + (seq_along(text) - 1) * cex,
      cex = 0.8,
      col = "grey30"
    )
  }
  invisible(x)
}


# -- Labels, legends and hints the plots share -------------------------------

# The label of a residual axis.
residual_label <- function(x, what) {
  logged <- inherits(x, "rc_powerlaw_log")
  switch(
    what,
    difference = if (logged) "Residual (log scale)" else "Residual",
    scaled = "Scaled residual",
    percent = "Departure from the curve (%)"
  )
}


# The legend of the months, and beneath it that of the halves of a month:
# two, as they would not fit side by side. On a plot of the curve they go
# in the top left corner, otherwise along the top, `below` another legend.
month_legend <- function(colour_by, curve, below) {
  months <- graphics::legend(
    if (curve) "topleft" else "top",
    legend = month.abb,
    pch = 21,
    pt.bg = month_fills(),
    pt.lwd = 1.5,
    ncol = if (curve) 2 else 6,
    inset = c(0, if (!curve && below) 0.09 else 0),
    cex = 0.8,
    bty = "n"
  )$rect
  if (colour_by == "half-month") {
    graphics::legend(
      x = months$left + if (curve) 0 else months$w / 2,
      y = months$top - months$h,
      xjust = if (curve) 0 else 0.5,
      legend = c("Days 1-15", "Days 16-31"),
      pch = 21,
      col = ring_colours(),
      pt.lwd = 1.5,
      horiz = !curve,
      cex = 0.8,
      bty = "n"
    )
  }
}


# One colour for each month, evenly spaced around the colour wheel, so
# that December sits beside January.
month_fills <- function() {
  grDevices::hsv(h = (0:11) / 12, s = 0.85, v = 0.85)
}


# The ring of a gauging in the first and in the second half of a month.
ring_colours <- function() {
  c("black", "grey65")
}


# The fill and ring of each gauging, from its date. A gauging with no
# date has no fill.
month_style <- function(date, colour_by) {
  month <- as.integer(format(date, "%m"))
  second_half <- as.integer(format(date, "%d")) > 15
  ring <- rep("black", length(date))
  if (colour_by == "half-month") {
    ring[which(second_half)] <- ring_colours()[2]
  }
  list(fill = month_fills()[month], ring = ring)
}


# What to look for in a residual plot, given the fit's variance scheme.
residual_hint <- function(x, what) {
  scheme <- if (inherits(x, "rc_powerlaw_log")) "prop" else x$variance$type
  even <- "A band of even width about zero"
  switch(
    what,
    scaled = paste(even, "supports your variance model."),
    difference = if (scheme == "const") {
      "A megaphone shape suggests a non-constant variance model."
    } else if (scheme == "sum") {
      "The spread follows the uncertainties you gave; check the scaled plot."
    } else {
      "A megaphone shape is expected under your variance model."
    },
    percent = if (scheme == "prop") {
      paste(even, "is expected under your variance model.")
    } else {
      paste(even, "suggests a proportional variance model.")
    }
  )
}


# Small text inside the plot, along the bottom, wrapped to its width.
draw_hint <- function(text) {
  cex <- 0.8
  across <- 0.9 * graphics::par("pin")[1] /
    graphics::strwidth("x", units = "inches", cex = cex)
  graphics::text(
    graphics::grconvertX(0.5, "npc", "user"),
    graphics::grconvertY(0.02, "npc", "user"),
    paste(strwrap(text, width = across), collapse = "\n"),
    adj = c(0.5, 0),
    cex = cex,
    col = "grey30"
  )
}
