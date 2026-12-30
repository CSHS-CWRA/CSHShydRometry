set.seed(1)

test_that("the growing form keeps the lower power law rising", {
  skip_if_not_installed("RBaM")
  d <- RBaM::SauzeGaugings
  fit <- rc_powerlaw2(Q, H, data = d, combine = "growing", variance = "prop")
  expect_named(coef(fit), c("a1", "b1", "c1", "a2", "b2", "c2", "k"))
  expect_named(fit$curve_parameters, c("a", "b", "c", "k"))
  th <- as.list(coef(fit))
  h <- c(th$k - 0.5, th$k, th$k + 1, th$k + 3)
  lower <- th$a1 * (h - th$c1)^th$b1
  upper <- ifelse(h < th$k, 0, th$a2 * (h - th$k)^th$b2)
  expect_equal(predict(fit, new_stage = h)$fit, lower + upper)
  # unlike "add", which holds the lower power law at the breakpoint
  add <- rc_powerlaw2(Q, H, data = d, combine = "add", variance = "prop")
  ta <- as.list(coef(add))
  expect_equal(
    predict(add, new_stage = ta$k + 1)$fit,
    ta$a1 * (ta$k - ta$c1)^ta$b1 + ta$a2
  )
  p <- predict(fit, new_stage = h, conflev = 0.95, method = method_boot(B = 10))
  expect_equal(attr(p, "B_success"), 10)
})
