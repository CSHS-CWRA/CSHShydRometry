fit <- rc_powerlaw(discharge, stage, data = thompson, variance = "prop")
gauged <- range(thompson$stage)

test_that("the default table runs from the gaugings to 20% above", {
  tab <- rating_table(fit)
  expect_s3_class(tab, "tbl_df")
  expect_named(tab, c("stage", "discharge", "extrapolated"))
  # in steps of 0.01, from the round stage at or below the lowest gauging
  expect_equal(diff(tab$stage), rep(0.01, nrow(tab) - 1))
  expect_equal(min(tab$stage), floor(gauged[1] * 100) / 100)
  top <- gauged[2] + 0.2 * diff(gauged)
  expect_true(max(tab$stage) >= top && max(tab$stage) < top + 0.01)
  expect_equal(tab, rating_table(fit, by = 0.01))
  # a lowest gauging on a round stage is where the table starts
  round_fit <- rc_powerlaw(discharge, round(stage, 1), data = thompson)
  expect_equal(min(rating_table(round_fit, by = 0.1)$stage), 0.4)
})

test_that("a default step that suits no table is an error", {
  # stage in centimetres: 0.01 would be a tenth of a millimetre
  cm <- rc_powerlaw(discharge, stage * 100, data = thompson)
  expect_error(rating_table(cm), "rows")
  expect_equal(nrow(rating_table(cm, by = 100, to = 800)), 9)
})

test_that("a table that falls or goes below zero comes with a warning", {
  cubic <- rc_poly(discharge, stage, data = thompson, degree = 3)
  expect_warning(
    rating_table(cubic, by = 0.1, extend = c(0.3, 0)),
    "falls as the stage rises"
  )
  line <- rc_poly(discharge, stage, data = thompson, degree = 1, variance = "const")
  expect_warning(rating_table(line, by = 0.5, from = -5), "below zero")
  expect_no_warning(rating_table(cubic, by = 0.1, extend = c(0, 0)))
  expect_no_warning(rating_table(fit, extend = c(1, 1)))
})

test_that("discharge is the curve at each stage", {
  tab <- rating_table(fit, by = 0.5)
  expect_equal(tab$discharge, predict(fit, new_stage = tab$stage)$fit)
})

test_that("stages outside the gaugings are marked", {
  tab <- rating_table(fit, by = 0.5, extend = c(0.1, 0.2))
  expect_equal(
    tab$extrapolated,
    tab$stage < gauged[1] | tab$stage > gauged[2]
  )
  expect_true(any(tab$extrapolated))
  inside <- rating_table(fit, n = 5, extend = c(0, 0))
  expect_false(any(inside$extrapolated))
  expect_equal(range(inside$stage), gauged)
})

test_that("`n` gives that many evenly spaced stages", {
  tab <- rating_table(fit, n = 10)
  expect_equal(nrow(tab), 10)
  expect_equal(min(tab$stage), gauged[1])
  expect_equal(max(tab$stage), gauged[2] + 0.2 * diff(gauged))
})

test_that("`by` steps from the lowest stage until the highest is reached", {
  # passed where `by` does not divide the range
  tab <- rating_table(fit, by = 0.4, from = 0.5, to = 3)
  expect_equal(tab$stage, c(0.5, 0.9, 1.3, 1.7, 2.1, 2.5, 2.9, 3.3))
  # reached exactly where it does
  tab <- rating_table(fit, by = 0.1, from = 1, to = 1.3)
  expect_equal(tab$stage, c(1, 1.1, 1.2, 1.3))
  # one end given, the other from the gaugings
  tab <- rating_table(fit, by = 1, to = 3)
  expect_equal(tab$stage, 0:3)
})

test_that("limits pass through to predict()", {
  tab <- rating_table(fit, n = 4, conflev = 0.95, predlev = 0.9)
  expect_named(
    tab,
    c(
      "stage",
      "discharge",
      "ci_lwr",
      "ci_upr",
      "pi_lwr",
      "pi_upr",
      "extrapolated"
    )
  )
})

test_that("`n` and `by` cannot both be given", {
  expect_error(rating_table(fit, n = 10, by = 0.1), "not both")
  expect_error(rating_table(fit, 10))
})

test_that("bad arguments are rejected", {
  expect_error(rating_table(thompson, n = 10))
  expect_error(rating_table(fit, by = 0))
  expect_error(rating_table(fit, n = 1))
  expect_error(rating_table(fit, n = 10, extend = 0.2))
  expect_error(rating_table(fit, n = 10, extend = c(-0.1, 0.2)))
  expect_error(rating_table(fit, n = 10, from = 5, to = 2), "below")
})

test_that("every kind of fit gives a table", {
  fits <- list(
    rc_powerlaw_log(discharge, stage, data = thompson),
    rc_poly(discharge, stage, data = thompson),
    rc_loess(discharge, stage, data = thompson),
    rc_powerlaw2(
      discharge,
      stage,
      data = thompson,
      variance = "prop",
      breakpoint_start = 2
    )
  )
  for (f in fits) {
    tab <- rating_table(f, by = 1, from = 1)
    expect_equal(tab$stage, 1:10)
    expect_true(all(c("discharge", "extrapolated") %in% names(tab)))
  }
})
