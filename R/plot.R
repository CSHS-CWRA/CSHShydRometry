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
#' | `"difference"` | specified variances, alone or in a sum | The spread follows the variances you gave; check the scaled plot. |
#' | `"percent"` | proportional, or a fit on the log scale | A band of even width about zero is expected under your variance model. |
#' | `"percent"` | any other | A band of even width about zero suggests a proportional variance model. |
#'
#' The scaled residuals are the check of the variance scheme: whatever the
#' scheme, they should spread evenly. The other two show the scatter in
#' units that are easier to read, in which an even spread is right only
#' under some schemes. The plot of the curve has no hint.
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
#' @param new_stage,new_discharge The stage and discharge of gaugings the
#'   curve was not fitted to, to draw as well.
#' @param hint Whether to write what to look for along the bottom of a
#'   residual plot; see "Hints".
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
#'   new_stage = late$stage,
#'   new_discharge = late$discharge
#' )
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
  predlev = NULL,
  new_stage = NULL,
  new_discharge = NULL,
  hint = TRUE
) {
  what <- rlang::arg_match(what)
  checkmate::assert_flag(hint)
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
  # The curve and its limits, over the gaugings and any new ones.
  stages <- range(gaugings$stage, new_stage, na.rm = TRUE)
  lines <- stats::predict(
    x,
    new_stage = seq(stages[1], stages[2], length.out = 200),
    conflev = conflev,
    predlev = predlev
  )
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
        sd = if (what == "scaled") spread_at(x, new_stage)$scatter
      )
    }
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
  limits <- setdiff(names(lines), c("stage", "fit"))
  limits <- limits[!vapply(lines[limits], \(v) all(is.na(v)), logical(1))]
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
      values <- values[values > 0]
    }
    args[[lim]] <- range(values)
    if (axis == "y" && !curve) {
      # room for the legend above the points, and the hint below them
      span <- diff(args[[lim]])
      args[[lim]] <- args[[lim]] + span * c(-0.15 * hint, 0.15 * has_legend)
    }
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
#' @examples
#' fit <- rc_powerlaw(discharge, stage, data = thompson, variance = "prop")
#' qqnorm(fit)
#'
#' # With constant variance, which does not suit these gaugings
#' qqnorm(rc_powerlaw(discharge, stage, data = thompson))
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


# What to look for in a residual plot, given the fit's variance scheme.
residual_hint <- function(x, what) {
  scheme <- if (inherits(x, "rc_powerlaw_log")) "prop" else x$variance$type
  even <- "A band of even width about zero"
  switch(
    what,
    scaled = paste(even, "supports your variance model."),
    difference = if (scheme == "const") {
      "A megaphone shape suggests a non-constant variance model."
    } else if (scheme %in% c("spec", "sum")) {
      "The spread follows the variances you gave; check the scaled plot."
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
