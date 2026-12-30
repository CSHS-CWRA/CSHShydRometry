# Documentation for the datasets shipped with the package.

#' Thompson River gaugings
#'
#' Stage and discharge measurements from Water Survey of Canada station
#' 08LF051, Thompson River near Spences Bridge, British Columbia, used in the
#' examples: every discharge measurement from 1994 to 2024, in time order.
#' These are the discharge rows of [thompson_full], which has every field
#' visit. On three days (2011-12-13, 2013-05-29 and 2019-08-12) two
#' measurements were made, by different methods or boats; the Water Survey
#' confirmed that both are valid, so both are kept.
#'
#' Reported uncertainties are available for only 19 of the gaugings, so
#' `uncertainty_pct` is mostly `NA`. It is a percentage of the discharge at
#' two standard deviations, so the standard uncertainty of a discharge, in
#' cubic metres per second, is `uncertainty_pct / 100 * discharge / 2`.
#' A fit given `measurement_sd` needs one for every gauging, and so needs
#' either the subset with an uncertainty or uncertainties from elsewhere.
#'
#' The rating at the station has shifted over the decades: gaugings from
#' different periods depart from a single fitted curve by several percent in
#' opposite directions, and the Water Survey's rating table changed three
#' times between 2020 and 2024. A curve fitted to all 93 gaugings is fine for
#' illustration, but a rating for a given period should use gaugings from a
#' period of stable channel conditions; see `vignette("data-only")`.
#'
#' Five gaugings from 2013 to 2015, and all of them since June 2022, are
#' still provisional (see `approval`), and the Water Survey may revise them.
#'
#' @format A tibble with 93 rows and 6 columns:
#' \describe{
#'   \item{date}{Date of the measurement.}
#'   \item{stage}{Stage, in metres (the mean gauge height for the visit).}
#'   \item{discharge}{Discharge, in cubic metres per second.}
#'   \item{uncertainty_pct}{Reported uncertainty of the discharge, as a
#'     percentage of it at two standard deviations (the "IVE method, 2-sigma
#'     value"), or `NA` where none was given.}
#'   \item{rating_table}{The Water Survey's rating table in force at the
#'     gauging, such as `"11"`, or `NA` where none was recorded (all gaugings
#'     before 2020).}
#'   \item{approval}{`"final"`, or `"provisional"` where the Water Survey
#'     has not yet approved the measurement.}
#' }
#' @source Environment and Climate Change Canada (2026). Historical
#'   hydrometric data: Station 08LF051, Thompson River near Spences Bridge, BC
#'   (open water field visits, 1994-2024) \[Data set\]. Water Survey of
#'   Canada. <https://wateroffice.ec.gc.ca/>
#'
#'   Included with the permission of the Water Survey of Canada.
"thompson"

#' Thompson River field visits
#'
#' Every field visit to Water Survey of Canada station 08LF051, Thompson
#' River near Spences Bridge, British Columbia, from 1994 to 2024, in time
#' order. Most visits record only the stage; [thompson] has the discharge
#' measurements.
#'
#' Visits after November 2024 are left out because many of them are still
#' provisional. The Water Survey's export gives a remark, a control
#' condition and an approval for each visit, with column names and
#' categories in English and French; only the English is kept.
#'
#' @format A tibble with 459 rows and 18 columns:
#' \describe{
#'   \item{datetime}{Time of the visit, in UTC (local standard time is
#'     UTC-8).}
#'   \item{activity}{`"stage"` for a stage reading, or `"discharge"` for a
#'     discharge measurement.}
#'   \item{stage}{Stage, in metres: the gauge height for a stage reading,
#'     or the mean gauge height over a discharge measurement.}
#'   \item{discharge}{Discharge, in cubic metres per second.}
#'   \item{uncertainty_pct}{Reported uncertainty of the discharge, as a
#'     percentage of it at two standard deviations.}
#'   \item{rating_table}{The Water Survey's rating table in force, such as
#'     `"11"`.}
#'   \item{shift}{Shift applied to the base rating curve, in metres.}
#'   \item{deviation_base, deviation_shifted}{Departure of the measured
#'     discharge from the base and the shifted rating curve, as a fraction.}
#'   \item{control_condition, control_remarks}{The control and measurement
#'     conditions, as recorded.}
#'   \item{remarks}{Remarks on the visit, as recorded.}
#'   \item{width}{Channel width, in metres.}
#'   \item{area}{Cross-sectional area, in square metres.}
#'   \item{velocity}{Mean velocity, in metres per second.}
#'   \item{air_temp, water_temp}{Air and water temperature, in degrees
#'     Celsius.}
#'   \item{approval}{`"final"`, or `"provisional"` where the Water Survey
#'     has not yet approved the visit.}
#' }
#' @inherit thompson source
"thompson_full"

#' Gaugings of the Ardèche at Sauze
#'
#' The gaugings of the Ardèche River at Sauze-Saint-Martin, France, a
#' river with a clear change of hydraulic control, used in the
#' two-segment examples. The data are not part of this package: `sauze()`
#' takes them from the RBaM package (`RBaM::SauzeGaugings`), which must be
#' installed, and gives the columns the names used here.
#'
#' @return A tibble of 38 gaugings, with columns:
#' \describe{
#'   \item{`stage`}{Stage, in metres.}
#'   \item{`discharge`}{Discharge, in cubic metres per second.}
#'   \item{`uncertainty_sd`}{The standard uncertainty of the discharge, in
#'     cubic metres per second.}
#' }
#' @source The RBaM package; see `?RBaM::SauzeGaugings`.
#' @examplesIf requireNamespace("RBaM", quietly = TRUE)
#' sauze()
#' @export
sauze <- function() {
  rlang::check_installed("RBaM", reason = "for the Sauze gaugings.")
  tibble::tibble(
    stage = RBaM::SauzeGaugings$H,
    discharge = RBaM::SauzeGaugings$Q,
    uncertainty_sd = RBaM::SauzeGaugings$uQ
  )
}
