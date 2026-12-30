test_that("plot() draws every kind of fit and returns it invisibly", {
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  fits <- list(
    rc_powerlaw(discharge, stage, data = thompson, variance = "prop"),
    rc_powerlaw_log(discharge, stage, data = thompson),
    rc_poly(discharge, stage, data = thompson),
    rc_loess(discharge, stage, data = thompson)
  )
  for (fit in fits) {
    expect_invisible(out <- plot(fit))
    expect_identical(out, fit)
  }
  # arguments reach the gaugings, including labels and one value each
  expect_no_error(
    plot(fits[[1]], col = seq_len(nrow(thompson)), xlab = "Q")
  )
})

test_that("plot() draws limits where a level is given", {
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  fit <- rc_powerlaw(discharge, stage, data = thompson, variance = "prop")
  expect_no_error(plot(fit, conflev = 0.95))
  expect_no_error(plot(fit, predlev = 0.9))
  expect_no_error(plot(fit, conflev = 0.95, predlev = 0.95, log = "xy"))
  # the horizontal axis widens to hold the prediction limits
  plot(fit)
  narrow <- graphics::par("usr")[1:2]
  plot(fit, predlev = 0.95)
  wide <- graphics::par("usr")[1:2]
  expect_gt(wide[2], narrow[2])
  # prediction limits never hold measurement uncertainty, and say so where
  # the fit was told its gaugings'
  known <- thompson[!is.na(thompson$uncertainty_pct), ]
  measured <- rc_powerlaw(
    discharge,
    stage,
    data = known,
    measurement_sd = uncertainty_pct / 100 * discharge / 2
  )
  expect_message(
    plot(measured, predlev = 0.95),
    "leave out measurement uncertainty"
  )
  expect_no_message(plot(measured, conflev = 0.95))
  expect_no_message(plot(fit, predlev = 0.95))
  expect_error(plot(fit, conflev = 2))
})

test_that("plot() draws each type of residual, with limits", {
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  fits <- list(
    rc_powerlaw(discharge, stage, data = thompson, variance = "prop"),
    rc_powerlaw_log(discharge, stage, data = thompson),
    rc_poly(discharge, stage, data = thompson),
    rc_loess(discharge, stage, data = thompson)
  )
  for (fit in fits) {
    for (what in c("difference", "scaled", "percent")) {
      expect_invisible(plot(fit, what = what))
      # a loess fit notes that it has no prediction limits
      expect_no_error(suppressMessages(
        plot(fit, what = what, conflev = 0.95, predlev = 0.95)
      ))
    }
  }
  # the vertical axis holds the residuals, and widens for the limits
  fit <- fits[[1]]
  plot(fit, what = "percent")
  narrow <- graphics::par("usr")[3:4]
  expect_gte(max(residuals(fit, type = "percent")), narrow[1])
  expect_lte(max(residuals(fit, type = "percent")), narrow[2])
  plot(fit, what = "percent", predlev = 0.95)
  expect_gt(diff(graphics::par("usr")[3:4]), diff(narrow))
  expect_error(plot(fit, what = "relative"))
})

test_that("percent residuals are the departure from the curve", {
  for (fit in list(
    rc_powerlaw(discharge, stage, data = thompson, variance = "prop"),
    rc_powerlaw_log(discharge, stage, data = thompson)
  )) {
    expect_equal(
      residuals(fit, type = "percent"),
      100 * (thompson$discharge - fitted(fit)) / fitted(fit)
    )
  }
})

test_that("limits become residuals the way gaugings do", {
  fit <- rc_powerlaw(discharge, stage, data = thompson, variance = "prop")
  at <- predict(fit, new_stage = thompson$stage, predlev = 0.95)
  # a gauging sitting on a limit has that limit's residual
  on_limit <- fit
  on_limit$gaugings$discharge <- at$pi_upr
  for (type in c("difference", "scaled", "percent")) {
    expect_equal(
      residual_of(fit, at$pi_upr, at$fit, type),
      residuals(on_limit, type = type)
    )
  }
  # under proportional variance, scaled prediction limits sit near 2
  scaled <- residual_of(fit, at$pi_upr, at$fit, "scaled")
  expect_true(all(scaled > 1.9 & scaled < 2.3))
})

test_that("qqnorm() plots the scaled residuals of every kind of fit", {
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  fits <- list(
    rc_powerlaw(discharge, stage, data = thompson, variance = "prop"),
    rc_powerlaw_log(discharge, stage, data = thompson),
    rc_poly(discharge, stage, data = thompson),
    rc_loess(discharge, stage, data = thompson)
  )
  for (fit in fits) {
    expect_invisible(out <- qqnorm(fit))
    expect_equal(out$y, residuals(fit, type = "scaled"))
    expect_equal(out$x, qqnorm(out$y, plot.it = FALSE)$x)
  }
  expect_no_error(qqnorm(fits[[1]], col = "grey40", main = "", ylab = "z"))
  # the values alone, with nothing drawn
  expect_named(qqnorm(fits[[1]], plot.it = FALSE), c("x", "y"))
})

test_that("residual plots say what to look for, by variance scheme", {
  fits <- list(
    const = rc_powerlaw(discharge, stage, data = thompson, variance = "const"),
    prop = rc_powerlaw(discharge, stage, data = thompson, variance = "prop"),
    log = rc_powerlaw_log(discharge, stage, data = thompson),
    loess = rc_loess(discharge, stage, data = thompson, variance = "const"),
    known = rc_powerlaw(
      discharge,
      stage,
      data = thompson,
      measurement_sd = 0.05 * discharge
    )
  )
  hints <- sapply(fits, function(fit) {
    sapply(c("scaled", "difference", "percent"), residual_hint, x = fit)
  })
  expect_true(all(grepl("supports your variance model", hints["scaled", ])))
  expect_match(hints["difference", "const"], "suggests a non-constant")
  expect_match(hints["difference", "loess"], "suggests a non-constant")
  expect_match(hints["difference", "prop"], "megaphone shape is expected")
  expect_match(hints["difference", "log"], "megaphone shape is expected")
  expect_match(hints["difference", "known"], "uncertainties you gave")
  expect_match(hints["percent", "prop"], "is expected")
  expect_match(hints["percent", "log"], "is expected")
  expect_match(hints["percent", "const"], "suggests a proportional")
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  expect_no_error(plot(fits$prop, what = "scaled"))
  expect_no_error(plot(fits$prop, what = "scaled", hint = FALSE))
  expect_no_error(qqnorm(fits$prop, hint = FALSE))
  expect_error(plot(fits$prop, hint = NA), "hint")
})

test_that("plot_time() draws residuals over time, coloured or not", {
  pdf(NULL)
  on.exit(dev.off())
  fit <- rc_powerlaw(discharge, stage, data = thompson, date = date)
  expect_identical(plot_time(fit), fit)
  expect_no_error(plot_time(fit, what = "percent", colour_by = "month"))
  expect_no_error(plot_time(fit, colour_by = "half-month", hint = FALSE))
  new <- list(
    stage = c(2, 6),
    discharge = c(600, 2300),
    date = as.Date(c("2025-02-20", "2025-07-03"))
  )
  for (colour_by in list(NULL, "month")) {
    expect_no_error(
      plot_time(
        fit,
        colour_by = colour_by,
        new_stage = new$stage,
        new_discharge = new$discharge,
        new_date = new$date
      )
    )
  }
  expect_error(
    plot_time(fit, new_stage = new$stage, new_discharge = new$discharge),
    "given together"
  )
  expect_error(plot_time(fit, what = "curve"))
  expect_error(plot_time(fit, colour_by = "year"))
  undated <- rc_powerlaw(discharge, stage, data = thompson)
  expect_no_warning(expect_error(plot_time(undated), "no dates"))
})

test_that("new gaugings can be columns of new_data, with their uncertainty", {
  pdf(NULL)
  on.exit(dev.off())
  fit <- rc_powerlaw(discharge, stage, data = thompson, date = date)
  new <- tibble::tibble(
    h = c(2, 6),
    q = c(600, 2300),
    u = c(30, 100),
    when = as.Date(c("2025-02-20", "2025-07-03"))
  )
  for (what in c("curve", "scaled", "percent")) {
    expect_no_error(
      plot(
        fit,
        what = what,
        new_data = new,
        new_stage = h,
        new_discharge = q,
        new_measurement_sd = u
      )
    )
  }
  expect_no_error(
    plot_time(
      fit,
      new_data = new,
      new_stage = h,
      new_discharge = q,
      new_date = when,
      new_measurement_sd = u
    )
  )
  expect_error(plot(fit, new_data = new, new_stage = h), "given together")
  expect_error(plot(fit, new_stage = h, new_discharge = q))
})

test_that("plot() colours the gaugings by month", {
  pdf(NULL)
  on.exit(dev.off())
  fit <- rc_powerlaw(discharge, stage, data = thompson, date = date)
  expect_no_error(plot(fit, colour_by = "half-month", conflev = 0.95))
  expect_no_error(plot(fit, what = "percent", colour_by = "month"))
  undated <- rc_powerlaw(discharge, stage, data = thompson)
  expect_no_warning(
    expect_error(plot(undated, colour_by = "month"), "no dates")
  )
})

test_that("month and half-month give the fill and the ring", {
  date <- as.Date(c("2020-01-15", "2020-01-16", "2020-12-31", NA))
  style <- month_style(date, "half-month")
  expect_identical(style$fill, month_fills()[c(1, 1, 12, NA)])
  expect_identical(style$ring, c("black", "grey65", "grey65", "black"))
  expect_identical(month_style(date, "month")$ring, rep("black", 4))
})
