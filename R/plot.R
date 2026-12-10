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
#' Residuals over time are not drawn, because a fit does not keep the dates
#' of its gaugings. Plot [residuals()] against the dates, as in the
#' examples.
#'
#' @param x A rating curve fit.
#' @param ... Passed to [graphics::plot()] for the gaugings, such as `col`,
#'   `pch`, `main`, `xlim` or `log = "xy"`.
#' @param what What to plot: `"curve"` (the default) for the gaugings and
#'   the fitted curve, or a type of residual, as in [residuals()]:
#'   `"difference"`, `"scaled"` or `"percent"`.
#' @param conflev,predlev The level of the confidence limits and of the
#'   prediction limits to draw, such as `0.95`, or `NULL` (the default) for
#'   none; see [predict()]. Confidence limits are dashed and prediction
#'   limits dotted, and a legend says which is which.
#' @return `x`, invisibly. Called to draw the plot.
#' @examples
#' fit <- rc_powerlaw(discharge, stage, data = thompson, variance = "prop")
#' plot(fit)
#'
#' # With limits, and the gaugings styled
#' plot(fit, conflev = 0.95, predlev = 0.95, col = "grey40")
#'
#' # On log axes
#' plot(fit, predlev = 0.95, log = "xy")
#'
#' # Each gauging's departure from the curve, in percent
#' plot(fit, what = "percent", predlev = 0.95)
#'
#' # Residuals in standard deviations, to check the variance scheme
#' plot(fit, what = "scaled", predlev = 0.95)
#'
#' # Residuals over time, from the dates in the data
#' plot(
#'   thompson$date,
#'   residuals(fit, type = "percent"),
#'   xlab = "Date of gauging",
#'   ylab = "Departure from the curve (%)"
#' )
#' abline(h = 0, col = "grey")
#'
#' # Filling the gaugings by month, with a dark outline for those in the
#' # second half of the month
#' month <- as.integer(format(thompson$date, "%m"))
#' second_half <- as.integer(format(thompson$date, "%d")) > 15
#' month_col <- hcl.colors(12, "Dark 3")
#' plot(
#'   fit,
#'   pch = 21,
#'   bg = month_col[month],
#'   col = ifelse(second_half, "black", "grey80"),
#'   lwd = 2
#' )
#' legend(
#'   "bottomright",
#'   legend = month.abb,
#'   pt.bg = month_col,
#'   pch = 21,
#'   ncol = 3,
#'   bty = "n"
#' )
#' @export
plot.rating_curve <- function(
  x,
  ...,
  what = c("curve", "difference", "scaled", "percent"),
  conflev = NULL,
  predlev = NULL
) {
  what <- rlang::arg_match(what)
  gaugings <- x$gaugings
  args <- list(...)
  if (what == "curve") {
    lines <- rating_table(
      x,
      n = 200,
      extend = c(0, 0),
      conflev = conflev,
      predlev = predlev
    )
    lines$extrapolated <- NULL
    points <- list(x = gaugings$discharge, y = gaugings$stage)
    labels <- c(xlab = "Discharge", ylab = "Stage")
  } else {
    # The limits, turned into residuals like the gaugings.
    lines <- stats::predict(
      x,
      new_stage = seq(
        min(gaugings$stage),
        max(gaugings$stage),
        length.out = 200
      ),
      conflev = conflev,
      predlev = predlev
    )
    # A variance scheme sets the standard deviation from the fitted
    # discharge, so interpolating on it gives the value between gaugings:
    # exactly for constant and proportional variance.
    # ponytail: specified variances belong to gaugings, not stages, so
    # for var_spec() fits the scaled limits between gaugings are a guide.
    sd <- stats::approx(
      stats::fitted(x),
      residual_sd(x),
      xout = lines$fit,
      rule = 2,
      ties = mean
    )$y
    lines[-1] <- lapply(
      lines[-1],
      residual_of,
      object = x,
      fit = lines$fit,
      type = what,
      sd = sd
    )
    points <- list(x = gaugings$stage, y = stats::residuals(x, type = what))
    logged <- inherits(x, "rc_powerlaw_log")
    labels <- c(
      xlab = "Stage",
      ylab = switch(
        what,
        difference = if (logged) "Residual (log scale)" else "Residual",
        scaled = "Scaled residual",
        percent = "Departure from the curve (%)"
      )
    )
  }
  # A fit may not give the limits asked for; predict() says so.
  limits <- setdiff(names(lines), c("stage", "discharge", "fit"))
  limits <- limits[!vapply(lines[limits], \(v) all(is.na(v)), logical(1))]
  has_ci <- "ci_lwr" %in% limits
  has_pi <- "pi_lwr" %in% limits
  for (lab in names(labels)) {
    if (is.null(args[[lab]])) {
      args[[lab]] <- labels[[lab]]
    }
  }
  # Make room for the limits, which reach beyond the gaugings, and in a
  # residual plot for the legend above them.
  across <- if (what == "curve") "x" else "y"
  lim <- paste0(across, "lim")
  if (is.null(args[[lim]]) && length(limits)) {
    shown <- c(points[[across]], unlist(lines[limits]))
    shown <- shown[is.finite(shown)]
    if (grepl(across, c(args[["log"]], "")[1])) {
      shown <- shown[shown > 0]
    }
    args[[lim]] <- range(shown)
    if (what != "curve") {
      args[[lim]][2] <- args[[lim]][2] + 0.15 * diff(args[[lim]])
    }
  }
  do.call(graphics::plot, c(points, args))
  draw <- function(column, ...) {
    if (what == "curve") {
      graphics::lines(lines[[column]], lines$stage, ...)
    } else {
      graphics::lines(lines$stage, lines[[column]], ...)
    }
  }
  if (what == "curve") {
    draw("discharge", lwd = 2)
  } else {
    graphics::abline(h = 0, col = "grey")
  }
  for (limit in limits) {
    draw(limit, lty = if (startsWith(limit, "ci")) 2 else 3)
  }
  if (length(limits)) {
    curve <- what == "curve"
    graphics::legend(
      if (curve) "bottomright" else "top",
      legend = c(
        if (curve) "Fitted curve",
        if (has_ci) paste0(100 * conflev, "% confidence limits"),
        if (has_pi) paste0(100 * predlev, "% prediction limits")
      ),
      lty = c(if (curve) 1, if (has_ci) 2, if (has_pi) 3),
      lwd = c(if (curve) 2, if (has_ci) 1, if (has_pi) 1),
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
#' @return A list with elements `x`, the normal quantiles, and `y`, the
#'   scaled residuals, invisibly, as [stats::qqnorm()] returns.
#' @examples
#' fit <- rc_powerlaw(discharge, stage, data = thompson, variance = "prop")
#' qqnorm(fit)
#'
#' # With constant variance, which does not suit these gaugings
#' qqnorm(rc_powerlaw(discharge, stage, data = thompson))
#' @importFrom stats qqnorm
#' @export
qqnorm.rating_curve <- function(y, ...) {
  args <- list(...)
  if (is.null(args[["ylab"]])) {
    args[["ylab"]] <- "Scaled residual"
  }
  scaled <- stats::residuals(y, type = "scaled")
  out <- do.call(stats::qqnorm, c(list(scaled), args))
  if (!isFALSE(args[["plot.it"]])) {
    graphics::abline(0, 1)
  }
  invisible(out)
}
