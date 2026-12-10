#' Make a rating table from a fitted curve
#'
#' A table of stages and the discharge the curve gives at each, for looking
#' up the discharge that goes with a stage. By default the table runs from
#' the lowest gauged stage to 20% above the highest.
#'
#' Each discharge is the curve evaluated at that stage, from [predict()].
#' For a stage between two rows, interpolate between them. A rating curve
#' bends, so straight-line interpolation in a coarse table usually comes
#' out high; a fine step, such as `by = 0.01`, makes the difference
#' negligible.
#'
#' Rows beyond the gaugings continue the fitted curve and are marked in
#' `extrapolated`. Nothing checks that the curve still holds there: above
#' the highest gauging the channel may spill onto a floodplain or the
#' control may change.
#'
#' @param object A rating curve fit.
#' @param ... Passed to [predict()], such as `conflev` and `predlev` for
#'   confidence and prediction limits. See the `predict()` method for the
#'   fit, such as [predict.rc_powerlaw()].
#' @param n,by How finely to divide the table; supply one, by name. `n` is
#'   the number of stages, evenly spaced. `by` is the step between stages,
#'   in the units of stage.
#' @param from,to The lowest and highest stage in the table. By default
#'   they come from the gaugings and `extend`.
#' @param extend How far to go beyond the gaugings where `from` or `to` is
#'   not given: two proportions of the gauged range of stage, the first
#'   below the lowest gauging and the second above the highest.
#' @return A tibble with one row per stage, and columns:
#' \describe{
#'   \item{stage}{The stage. With `by`, an end of the table that comes from
#'     the gaugings is moved outward to a multiple of `by`, so that the
#'     stages are round numbers.}
#'   \item{discharge}{The discharge on the curve; `NaN` below the stage at
#'     which a power law reaches zero flow.}
#'   \item{ci_lwr, ci_upr, pi_lwr, pi_upr}{Limits, where asked for; see
#'     [predict()].}
#'   \item{extrapolated}{`TRUE` where the stage is outside the gaugings.}
#' }
#' @examples
#' fit <- rc_powerlaw(discharge, stage, data = thompson, variance = "prop")
#' rating_table(fit, by = 0.01)
#' rating_table(fit, n = 10)
#'
#' # Only the gauged range, with confidence limits
#' rating_table(fit, by = 0.5, extend = c(0, 0), conflev = 0.95)
#'
#' # To a chosen stage
#' rating_table(fit, by = 0.5, to = 12)
#' @export
rating_table <- function(
  object,
  ...,
  n,
  by,
  from = NULL,
  to = NULL,
  extend = c(0, 0.2)
) {
  checkmate::assert_class(object, "rating_curve")
  rlang::check_exclusive(n, by)
  checkmate::assert_number(from, null.ok = TRUE, finite = TRUE)
  checkmate::assert_number(to, null.ok = TRUE, finite = TRUE)
  checkmate::assert_numeric(
    extend,
    lower = 0,
    finite = TRUE,
    any.missing = FALSE,
    len = 2
  )
  gauged <- range(object$gaugings$stage)
  lowest <- if (is.null(from)) gauged[1] - extend[1] * diff(gauged) else from
  highest <- if (is.null(to)) gauged[2] + extend[2] * diff(gauged) else to
  if (lowest >= highest) {
    stop("`from` must be below `to`.", call. = FALSE)
  }
  if (missing(by)) {
    checkmate::assert_int(n, lower = 2)
    stage <- seq(lowest, highest, length.out = n)
  } else {
    checkmate::assert_number(by, finite = TRUE)
    if (by <= 0) {
      stop("`by` must be positive.", call. = FALSE)
    }
    # An end taken from the gaugings moves outward to a multiple of `by`;
    # an end the user gave is kept. The tolerance stops a value already
    # on a multiple from moving a whole step through rounding error.
    tol <- 1e-8
    if (is.null(from)) {
      lowest <- by * floor(lowest / by + tol)
    }
    steps <- (highest - lowest) / by
    steps <- if (is.null(to)) ceiling(steps - tol) else floor(steps + tol)
    # Rounded to tidy binary noise such as 0.30000000000000004
    stage <- signif(lowest + by * seq(0, steps), 12)
  }
  out <- stats::predict(object, new_stage = stage, ...)
  names(out)[names(out) == "fit"] <- "discharge"
  out$extrapolated <- stage < gauged[1] | stage > gauged[2]
  out
}
