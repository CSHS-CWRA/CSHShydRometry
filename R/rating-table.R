#' Make a rating table from a fitted curve
#'
#' A table of stages and the discharge the curve gives at each, for looking
#' up the discharge that goes with a stage. By default the table runs from
#' the lowest gauged stage to 20% above the highest, in steps of 0.01.
#'
#' Each discharge is the curve evaluated at that stage, from [predict()].
#' For a stage between two rows, interpolate between them. A rating curve
#' bends, so straight-line interpolation in a coarse table usually comes
#' out high; a fine step, such as the default, makes the difference
#' negligible.
#'
#' Rows beyond the gaugings continue the fitted curve and are marked in
#' `extrapolated`. Nothing checks that the curve still holds there: above
#' the highest gauging the channel may spill onto a floodplain or the
#' control may change. A table in which the discharge falls as the stage
#' rises, or is below zero, comes with a warning: a polynomial or loess
#' curve can do either, mostly beyond the gaugings.
#'
#' @param object A rating curve fit.
#' @param ... Passed to [predict()], such as `conflev` and `predlev` for
#'   confidence and prediction limits. See the `predict()` method for the
#'   fit, such as [predict.rc_powerlaw()].
#' @param by The step between stages, in the units of stage: 0.01 by
#'   default, which is a centimetre where the stage is in metres. The
#'   table starts at the lowest stage and adds `by` until the highest
#'   stage is reached or passed.
#' @param n In place of `by`, the number of stages, evenly spaced from
#'   the lowest to the highest.
#' @param from,to The lowest and highest stage in the table. By default
#'   they come from the gaugings and `extend`, and with `by`, the lowest
#'   is rounded down to a multiple of it, so that the stages are round
#'   numbers.
#' @param extend How far to go beyond the gaugings where `from` or `to` is
#'   not given: two proportions of the gauged range of stage, the first
#'   below the lowest gauging and the second above the highest.
#' @return A tibble with one row per stage, and columns:
#' \describe{
#'   \item{stage}{The stage.}
#'   \item{discharge}{The discharge on the curve; zero at or below the
#'     offset of a power law.}
#'   \item{ci_lwr, ci_upr, pi_lwr, pi_upr}{Limits, where asked for; see
#'     [predict()].}
#'   \item{extrapolated}{`TRUE` where the stage is outside the gaugings.}
#' }
#' @examples
#' fit <- rc_powerlaw(discharge, stage, data = thompson)
#' rating_table(fit)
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
  by = 0.01,
  n = NULL,
  from = NULL,
  to = NULL,
  extend = c(0, 0.2)
) {
  checkmate::assert_class(object, "rating_curve")
  if (!is.null(n) && !missing(by)) {
    stop("Give `by` or `n`, not both.", call. = FALSE)
  }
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
  if (!is.null(n)) {
    checkmate::assert_int(n, lower = 2)
    stage <- seq(lowest, highest, length.out = n)
  } else {
    checkmate::assert_number(by, finite = TRUE)
    if (by <= 0) {
      stop("`by` must be positive.", call. = FALSE)
    }
    if (is.null(from)) {
      # start on a round stage; the tolerance keeps one that is a
      # multiple of `by` already
      lowest <- floor(lowest / by + 1e-8) * by
    }
    # The tolerance stops a range that `by` divides evenly from gaining a
    # step through rounding error; signif() tidies binary noise such as
    # 0.30000000000000004.
    steps <- ceiling((highest - lowest) / by - 1e-8)
    if (missing(by) && steps > 1e4) {
      stop(
        "In steps of 0.01, the default, the table would have ", steps + 1,
        " rows. If the stage is not in metres or feet, give a step that ",
        "suits its units as `by`, or the number of rows as `n`.",
        call. = FALSE
      )
    }
    stage <- signif(lowest + by * seq(0, steps), 12)
  }
  out <- stats::predict(object, new_stage = stage, ...)
  names(out)[names(out) == "fit"] <- "discharge"
  falls <- falling_stages(out$stage, out$discharge)
  if (!is.null(falls)) {
    warning(
      "The discharge in this table falls as the stage rises, between ",
      "stages ", format(signif(falls[1], 4)), " and ",
      format(signif(falls[2], 4)), ", which a rating table should not. ",
      "The curve cannot be relied on there.",
      call. = FALSE
    )
  }
  if (any(out$discharge < 0, na.rm = TRUE)) {
    warning(
      "The table has discharges below zero, up to stage ",
      format(signif(max(out$stage[which(out$discharge < 0)]), 4)),
      ". The curve cannot be relied on there.",
      call. = FALSE
    )
  }
  out
}
