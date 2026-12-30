# The package-level help page, ?CSHShydRometry. Its title, description and
# links come from DESCRIPTION; the sections below are added to them. The
# authors are written out because roxygen's default lists the maintainer
# separately from, and not among, the authors: keep them in step with
# Authors@R in DESCRIPTION.

#' @section Fitting a rating curve:
#' Every model is fitted by a `rc_*()` constructor and evaluated by a
#' `predict()` method. The constructors take discharge and stage — as vectors,
#' or as column names with a `data` argument — and return an object carrying
#' `"rating_curve"` as its top-level class; see [rating_curve].
#'
#' Single segment:
#' \itemize{
#'   \item [rc_powerlaw()] — power law fitted by least squares on the original
#'     scale.
#'   \item [rc_powerlaw_log()] — power law fitted by least squares on the
#'     log-log scale.
#' }
#' In both, the offset \eqn{c} is estimated, or held at a value given as
#' `offset`.
#' \itemize{
#'   \item [rc_poly()], [rc_loess()] — polynomial and loess alternatives.
#' }
#'
#' Two segments, joined at an estimated breakpoint:
#' \itemize{
#'   \item [rc_powerlaw2()] — with `combine = "replace"`: the upper power
#'     law takes over from the lower at the breakpoint; with
#'     `combine = "add"`: it adds to the discharge carried at the
#'     breakpoint; with `combine = "growing"`: it adds to the lower power
#'     law, which goes on rising.
#' }
#'
#' By Bayesian inference, with priors from the hydraulic controls (the
#' BaRatin method, run by BaM through the RBaM package):
#' \itemize{
#'   \item [rc_powerlaw_bayes()], [rc_powerlaw2_bayes()] — one and two
#'     segments. Priors are made with the [controls] functions, the
#'     [priors][priors] they take, and [elicit()].
#' }
#'
#' @section Variance:
#' The constructors that take `variance` offer these models of how the
#' gaugings scatter about the curve. `r lifecycle::badge("experimental")`
#' This interface may change:
#' \itemize{
#'   \item [var_prop()] — scatter proportional to the flow, the default.
#'   \item [var_const()] — the same scatter at every flow (constant variance).
#'   \item [var_power()] — scatter proportional to a power of the flow, with
#'     the power estimated; [rc_powerlaw()] only at this time.
#'   \item [var_linear()] — scatter with a constant part and a part
#'     proportional to the flow, both estimated.
#' }
#' The standard deviation of each gauging's measurement error goes to the
#' fitting function as `measurement_sd`, and the scheme then describes
#' only the scatter beyond it. See [variance].
#'
#' @section Confidence and prediction limits:
#' [predict()][predict.rating_curve] returns the same columns whatever
#' the model, the method or the variance scheme: `stage`, `fit`, and, when
#' `conflev` or `predlev` is given, `ci_lwr`/`ci_upr` and
#' `pi_lwr`/`pi_upr`; `pred_sd` with `include_pred_sd = TRUE`; and
#' `extrapolated`, which marks the stages outside the gaugings. Quantities
#' that cannot be computed come back as `NA` rather than as missing
#' columns, so results from different approaches stack directly.
#'
#' For every least-squares fit, `predict()` takes a `method`. The default,
#' [method_delta()], is fast, but unreliable near the breakpoint of a
#' two-segment curve, where the curve has a corner. [method_boot()], a
#' bootstrap, costs a refit per resample and behaves much better there.
#' Bayesian fits take no `method`: their limits come from the posterior
#' draws. [rating_table()] makes a table of stage and discharge from any
#' fit, and [plot()][plot.rating_curve], [plot_time()] and [qqnorm()]
#' draw the checks.
#'
#' @section Data:
#' [thompson] ships with the package and suits the single-segment models. The
#' two-segment examples prefer the Ardeche at Sauze, from [sauze()],
#' which has a clearer change of control. Its gaugings come from the RBaM
#' package, a suggested dependency, which the Bayesian fits also use to
#' run BaM.
#'
#' @section Where to start:
#' `vignette("data-only")` works through a rating curve from the gaugings
#' alone, and `vignette("bayesian")` through one that also uses what is
#' known of the hydraulic controls.
#'
#' @author
#' Vincenzo Coia (maintainer,
#' \email{vincenzo.coia@@gmail.com}), R. Dan Moore, and Paul Whitfield.
#' @keywords internal
"_PACKAGE"

# Import from tibble so that loading this package loads it. Every table the
# package returns or ships is a tibble, and a tibble only behaves like one
# (printing, `[`, no partial matching with `$`) once tibble is loaded;
# calling it with `tibble::` alone would load it only on first use.
#' @importFrom tibble tibble
#' @importFrom lifecycle deprecated
NULL
