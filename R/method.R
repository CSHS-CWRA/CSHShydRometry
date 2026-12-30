# How limits are computed: the `method` argument of predict().

#' How confidence and prediction limits are computed
#'
#' These go in the `method` argument of
#' [predict()][predict.rating_curve], for a fit made by least squares.
#' `method_delta()`, the default, gives the fit's own analytic limits, and
#' has no settings. `method_boot()` gives bootstrap limits, and holds the
#' bootstrap's settings. The strings `"delta"` and `"boot"` are shorthand
#' for the two with their defaults. See "Choosing a method" and "The
#' bootstrap" in [predict()][predict.rating_curve] for what each does and
#' assumes.
#'
#' @section What is resampled:
#' `type = "cases"` resamples the gaugings, stage and discharge together,
#' with replacement. It assumes nothing of how the gaugings scatter, so its
#' confidence limits hold where the variance scheme is wrong. A resample
#' can miss a part of the curve that few gaugings cover: the highest
#' flows, or a gauging of no flow, without which the offset is free to
#' fall.
#'
#' `type = "parametric"` keeps every gauging's stage, and draws a new
#' discharge for each from the fitted model: normal about the fitted
#' curve, with the standard deviation the fit gives that gauging (on the
#' log scale for [rc_powerlaw_log()]). Every resample covers the stages
#' the gaugings do, which helps with few gaugings, but its limits are only
#' as good as the fitted model, variance scheme included.
#'
#' A normal draw can fall below zero where the fit leaves scatter at low
#' flow, as under [var_const()] or [var_linear()]. For a power law, such
#' a discharge is drawn again, since the fit takes no negative discharge:
#' the draws are from the normal cut off at zero. The cut raises the
#' draws at the lowest gaugings a little, and the limits there with
#' them. It does not arise under [var_prop()], where the scatter shrinks
#' with the flow; a gauging of no flow then has no scatter, and is a
#' gauging of no flow in every resample. Polynomial and loess fits take
#' any discharge, and draw without the cut.
#'
#' Either way the bootstrap's random numbers are R's: call [set.seed()]
#' first for limits that can be reproduced.
#'
#' @param B The number of resamples that must fit successfully.
#' @param max_tries_factor A cap on the attempts, `B * max_tries_factor`,
#'   so that the bootstrap ends even if many resamples fail to fit.
#' @param type What is resampled: `"cases"` (the default), the gaugings;
#'   or `"parametric"`, discharges drawn from the fitted model. See "What
#'   is resampled".
#' @param progress Whether to show a progress bar while the resamples
#'   are fitted, which can take minutes for a two-segment curve. The
#'   default shows one in an interactive session, and none in a script or
#'   a report.
#' @return An object of class `rc_method`, for the `method` argument of
#'   [predict()][predict.rating_curve].
#' @seealso [predict()][predict.rating_curve]
#' @examples
#' fit <- rc_powerlaw(discharge, stage, data = thompson)
#'
#' # B is small here to keep the examples quick
#' set.seed(1)
#' predict(fit, c(1, 3, 6), conflev = 0.95, method = method_boot(B = 50))
#'
#' # discharges drawn from the fitted model, at the gauged stages
#' set.seed(1)
#' predict(
#'   fit,
#'   c(1, 3, 6),
#'   conflev = 0.95,
#'   method = method_boot(B = 50, type = "parametric")
#' )
#' @export
method_boot <- function(
  B = 1000,
  max_tries_factor = 3,
  type = c("cases", "parametric"),
  progress = rlang::is_interactive()
) {
  B <- checkmate::assert_count(B, positive = TRUE, coerce = TRUE)
  checkmate::assert_number(max_tries_factor, lower = 1)
  type <- rlang::arg_match(type)
  checkmate::assert_flag(progress)
  structure(
    list(
      name = "boot",
      B = B,
      max_tries_factor = max_tries_factor,
      type = type,
      progress = progress
    ),
    class = "rc_method"
  )
}


#' @rdname method_boot
#' @export
method_delta <- function() {
  structure(list(name = "delta"), class = "rc_method")
}


#' @export
print.rc_method <- function(x, ...) {
  if (x$name == "delta") {
    cat("Limits by the delta method\n")
  } else {
    cat(
      sprintf(
        "Limits by bootstrap: %d resamples, %s\n",
        x$B,
        switch(
          x$type,
          cases = "of the gaugings",
          parametric = "drawn from the fitted model"
        )
      )
    )
  }
  invisible(x)
}


# The `method` argument of predict(), as an `rc_method`: one as given, or
# the one a string is shorthand for.
resolve_method <- function(method) {
  if (inherits(method, "rc_method")) {
    return(method)
  }
  if (!is.character(method)) {
    stop(
      "`method` must be `method_delta()` or `method_boot()`, or \"delta\" ",
      "or \"boot\" for either with its defaults.",
      call. = FALSE
    )
  }
  switch(
    rlang::arg_match0(method, c("delta", "boot"), arg_nm = "method"),
    delta = method_delta(),
    boot = method_boot()
  )
}
