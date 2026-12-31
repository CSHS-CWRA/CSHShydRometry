# Bayesian power-law fits. The sampling is done by BaM, the engine behind
# BaRatin, through the RBaM package; everything after it is done here, from
# the posterior draws kept on the fit.

# -- The fitting functions ---------------------------------------------------

#' Fit a power-law rating curve by Bayesian inference
#'
#' `rc_powerlaw_bayes()` fits the single power law of [rc_powerlaw()], and
#' `rc_powerlaw2_bayes()` the two-segment curve of
#' [rc_powerlaw2()], by Bayesian inference: what is known of the
#' river's hydraulic controls goes in as priors, and the gaugings update
#' them. This is the BaRatin method (Le Coz et al., 2014). Where gaugings
#' are few, or the curve must reach beyond them, the priors carry
#' information that a least-squares fit has no way to use. A fit can be
#' made with as few as two gaugings; the fewer there are, the more the
#' curve is the priors'.
#'
#' @section Software needed:
#' The posterior is sampled by BaM, a separate program, run through the
#' RBaM package. Install RBaM, then BaM, once, with [install_bam()].
#' Only fitting needs BaM: a fit keeps its posterior draws, so
#' [predict()][predict.rating_curve], [coef()], [plot()] and the other
#' methods work on a saved fit anywhere.
#'
#' @section The curve:
#' With `h` the stage, a single segment is `a (h - c)^b`, and zero below
#' `c`. For two segments, the curve below the breakpoint `k` is
#' `a1 (h - c1)^b1`, and above it:
#'
#' * `"replace"`: `a2 (h - c2)^b2`. Priors are for `a2` and `b2`, and `c2`
#'   follows from the segments meeting at `k`. ([rc_powerlaw2()]
#'   estimates `c2` and derives `a2`: the same curves, described
#'   differently.)
#' * `"growing"`: `a1 (h - c1)^b1 + a2 (h - k)^b2`.
#'
#' The `"add"` form of [rc_powerlaw2()] is not available: BaM cannot
#' fit it.
#'
#' @section The scatter:
#' `variance` takes [var_const()], [var_prop()] or [var_linear()] for
#' scatter that is estimated; [var_power()] is not available. Where the
#' gaugings come with uncertainties of their own, give them as
#' `measurement_sd`, and the scheme describes the scatter beyond them:
#' `measurement_sd = uncertainty_sd` with `variance = var_linear()` is
#' BaRatin's usual error model. See "Measurement uncertainty" in
#' [variance].
#'
#' The scatter's parameters are named for the standard deviation they
#' give a gauging: `sd` under [var_const()]; `scale` under [var_prop()],
#' where it is `scale * discharge`; and `intercept` and `scale` under
#' [var_linear()], where it is `intercept + scale * discharge`. They have
#' flat priors over the positive numbers: nothing is assumed of how much
#' the gaugings scatter. They cannot yet be changed. The fit records them
#' with the curve's, in `fit$priors`.
#'
#' BaM has no scatter that is proportional to the flow alone. Under
#' [var_prop()] the fit uses BaM's linear scatter,
#' `intercept + scale * discharge`, with the intercept held between a
#' half and one millionth of the median gauged discharge, and reports
#' it as zero. That is far too small to show in an estimate or a limit;
#' at a gauging of no flow, it stands in for no scatter at all.
#'
#' @section What to check:
#' The posterior is sampled by Markov chain Monte Carlo, which is only an
#' approximation until the sampler has settled, and it does not always
#' settle. So the sampler is run four times, and the fit checks that the
#' runs agree and that their draws are not too alike to say much. If not,
#' it warns that the sampler has not settled, and names the parameters at
#' fault. Take that warning at its word: the estimates and limits of
#' such a fit can be far out. [plot_trace()] shows what went wrong.
#'
#' A sampler that will not settle is nearly always being asked to learn
#' too much from the gaugings alone. A power law's coefficient, exponent
#' and offset can stand in for one another, so that the gaugings fix the
#' curve well and each parameter poorly, and the sampler is slow to cover
#' the many combinations that fit. Priors are the cure, where they say
#' more than the gaugings do: the control functions work them out from a
#' control's kind and dimensions (see [controls]), and holding the
#' exponent at the number its kind of control gives settles a single
#' power law at once. A vague prior on one parameter is seldom enough.
#' Raising `n_draws` helps too, slowly. With the default priors, which
#' know nothing, expect the warning: where the gaugings are all there
#' is, fit by least squares, with [rc_powerlaw()] or [rc_powerlaw2()].
#'
#' The checks are the split R-hat and the effective sample size of
#' Gelman et al. (2013), kept in `fit$diagnostics`. R-hat compares the
#' runs, and each run's first half with its second: it is 1 when they
#' agree, and the fit asks for less than 1.05. The effective sample size
#' is the number of independent draws that would say as much as the
#' draws kept, which follow one another closely: the fit asks for 100.
#' Every run starts from the same values, so runs that all settle in one
#' of several separate regions would pass unnoticed. Packages such as
#' posterior and coda have further checks, and take `fit$draws` as it is.
#'
#' @section Gaugings of no flow:
#' A gauging with a discharge of zero goes to the sampler with the rest,
#' and what it says depends on the scatter at no flow, as in
#' [rc_powerlaw()]. Under [var_prop()] there is none, so the gauging is
#' exact: the draws keep the lowest offset at or above its stage, and a
#' gauging with flow at or below that stage is an error. Under
#' [var_const()] and [var_linear()], and where `measurement_sd` gives the
#' gauging an uncertainty, it is a gauging like any other. Under
#' [var_linear()], one that the curve fits is taken as a sign that there
#' is little scatter at no flow, and draws `intercept` towards zero.
#'
#' @inheritParams rc_powerlaw2
#' @param control The hydraulic control that governs the flow, such as
#'   [control_channel_rect()]; see [controls]. Its arguments are the
#'   priors of the curve. It must be given: a Bayesian fit is for
#'   bringing in what is known of the river. [control_generic()] says
#'   that nothing is known of the control's kind, and the fit names the
#'   parameters left at their default priors in a message.
#' @param control_lower,control_upper For a two-segment curve, the
#'   control of the lower segment and that of the upper. Both must be
#'   given. The breakpoint's
#'   prior is the `activation` of `control_upper`, which must be given:
#'   nothing holds a breakpoint that the gaugings do not locate, so a flat
#'   prior for it is refused.
#' @param n_draws How many draws of the posterior to keep from each run
#'   of the sampler. It is run four times, to check that the runs agree,
#'   so a fit keeps four times as many in all: 1000 by default. A run is
#'   200 iterations for each draw: the first fifth of a
#'   run is discarded, and one in 160 of the rest kept. The sampling is
#'   random: call [set.seed()] first for a fit that can be reproduced.
#' @param progress Whether to show a progress bar while the sampler runs.
#'   By default, one is shown when R is used interactively. With the
#'   default `n_draws`, a fit takes five to ten seconds where the processx
#'   package is installed, which lets the four runs go side by side, and
#'   fifteen to thirty where it is not, and they go one after another.
#'   The draws are the same either way.
#' @param combine How the two segments combine above the breakpoint:
#'   `"replace"` (the default) or `"growing"`. See "The curve".
#' @param variance How the gaugings scatter about the curve, beyond any
#'   `measurement_sd`. The default, `var_prop()`, is a standard deviation
#'   proportional to the flow. See "The scatter".
#' @return An object of class `c("rc_powerlaw_bayes", "rc_bayes",
#'   "rating_curve")` or `c("rc_powerlaw2_bayes", "rc_bayes",
#'   "rating_curve")`; see [rating_curve] for its contents.
#'   `curve_parameters` holds the parameters at the posterior mode: the
#'   draw with the highest posterior density. Beyond the usual elements:
#'
#'   * `draws`: a tibble of the posterior draws, one row each, with a
#'     column for each parameter of the curve and of the scatter (see
#'     "The scatter"); `log_posterior`; and `chain`, which of the
#'     sampler's four runs the draw is from.
#'   * `diagnostics`: a tibble with a row for each parameter sampled, and
#'     its `rhat` and effective sample size, `ess`; see "What to check".
#'   * `priors`: the priors used, defaults included.
#'
#'   Print the fit for the estimates of the curve and of the scatter,
#'   the priors, and the sampler's checks.
#' @references Le Coz, J., Renard, B., Bonnifait, L., Branger, F. and
#'   Le Boursicaud, R. (2014). Combining hydraulic knowledge and uncertain
#'   gaugings in the estimation of hydrometric rating curves: A Bayesian
#'   approach. *Journal of Hydrology*, 509, 573-587.
#'   \doi{10.1016/j.jhydrol.2013.11.016}
#'
#'   Gelman, A., Carlin, J. B., Stern, H. S., Dunson, D. B., Vehtari, A.
#'   and Rubin, D. B. (2013). *Bayesian data analysis* (3rd ed.). CRC
#'   Press.
#' @seealso [priors] and [controls] for the priors; [plot_trace()] to
#'   look at the sampling; [predict()][predict.rating_curve] for discharge
#'   at given stages, with credible and prediction limits.
#' @examples
#' # Not run: this needs BaM, which `install_bam()` installs.
#' \dontrun{
#' sauze <- sauze()
#'
#' # Suppose a riffle about 28 m wide controls low flows, and the main
#' # channel takes over at about 1 m. (These dimensions are made up, to
#' # show the functions; they are not a survey of the Ardeche.)
#' riffle <- control_weir_rect(
#'   activation = elicit(-1.5, 0, family = "normal"),
#'   width = elicit(20, 35, family = "normal")
#' )
#' channel <- control_channel_rect(
#'   activation = elicit(0, 2, family = "normal"),
#'   width = elicit(25, 40, family = "normal"),
#'   slope = elicit(0.0005, 0.002, family = "normal"),
#'   strickler = elicit(15, 35, family = "normal")
#' )
#' fit <- rc_powerlaw2_bayes(
#'   discharge,
#'   stage,
#'   data = sauze,
#'   measurement_sd = uncertainty_sd,
#'   variance = var_linear(),
#'   control_lower = riffle,
#'   control_upper = channel
#' )
#' fit
#' predict(fit, c(0, 2, 5), conflev = 0.95, predlev = 0.95)
#'
#' # whether the sampler settled: the fit warns if not
#' fit$diagnostics
#' plot_trace(fit)
#' }
#' @export
rc_powerlaw_bayes <- function(
  discharge,
  stage,
  ...,
  data = NULL,
  date = NULL,
  na_action = c("error", "drop"),
  measurement_sd = 0,
  variance = var_prop(),
  control,
  n_draws = 250,
  progress = rlang::is_interactive()
) {
  check_data_not_first(rlang::enquo(discharge), "rc_powerlaw_bayes")
  rlang::check_dots_empty()
  checkmate::assert_data_frame(data, null.ok = TRUE)
  if (missing(control)) {
    need_control("control")
  }
  rlang::check_required(discharge)
  rlang::check_required(stage)
  discharge <- rlang::eval_tidy(rlang::enquo(discharge), data)
  stage <- rlang::eval_tidy(rlang::enquo(stage), data)
  measurement_sd <- rlang::eval_tidy(rlang::enquo(measurement_sd), data)
  date <- rlang::eval_tidy(rlang::enquo(date), data)
  if (!is.null(date)) {
    return(fit_keeping_dates(rc_powerlaw_bayes, as.list(environment())))
  }
  bayes_fit(
    discharge,
    stage,
    measurement_sd = measurement_sd,
    controls = list(control = control),
    variance = variance,
    combine = NULL,
    fitter = "rc_powerlaw_bayes",
    n_draws = n_draws,
    na_action = rlang::arg_match(na_action),
    progress = progress
  )
}


#' @rdname rc_powerlaw_bayes
#' @export
rc_powerlaw2_bayes <- function(
  discharge,
  stage,
  ...,
  data = NULL,
  date = NULL,
  na_action = c("error", "drop"),
  measurement_sd = 0,
  combine = c("replace", "growing"),
  variance = var_prop(),
  control_lower,
  control_upper,
  n_draws = 250,
  progress = rlang::is_interactive()
) {
  check_data_not_first(rlang::enquo(discharge), "rc_powerlaw2_bayes")
  rlang::check_dots_empty()
  checkmate::assert_data_frame(data, null.ok = TRUE)
  if (identical(combine, "add")) {
    stop(
      "`combine = \"add\"` is not available in a Bayesian fit: BaM cannot ",
      "fit a lower segment held at its discharge at the breakpoint. Use ",
      "\"growing\", in which it goes on rising.",
      call. = FALSE
    )
  }
  # no variable is made of this: with dates, every variable here is
  # passed on as an argument
  if (
    missing(control_upper) ||
      (inherits(control_upper, "rc_control") &&
        inherits(control_upper$activation, "rc_prior_flat"))
  ) {
    stop(
      "Give a prior for the breakpoint: the `activation` of `control_upper`, ",
      "as in `control_upper = control_generic(activation = ",
      "prior_uniform(0.5, 3))`. Under a flat prior, nothing holds a ",
      "breakpoint that the gaugings do not locate; see ?priors.",
      call. = FALSE
    )
  }
  if (missing(control_lower)) {
    need_control("control_lower")
  }
  rlang::check_required(discharge)
  rlang::check_required(stage)
  discharge <- rlang::eval_tidy(rlang::enquo(discharge), data)
  stage <- rlang::eval_tidy(rlang::enquo(stage), data)
  measurement_sd <- rlang::eval_tidy(rlang::enquo(measurement_sd), data)
  date <- rlang::eval_tidy(rlang::enquo(date), data)
  if (!is.null(date)) {
    return(fit_keeping_dates(rc_powerlaw2_bayes, as.list(environment())))
  }
  bayes_fit(
    discharge,
    stage,
    measurement_sd = measurement_sd,
    controls = list(
      control_lower = control_lower,
      control_upper = control_upper
    ),
    variance = variance,
    combine = rlang::arg_match(combine),
    fitter = "rc_powerlaw2_bayes",
    n_draws = n_draws,
    na_action = rlang::arg_match(na_action),
    progress = progress
  )
}


# A Bayesian fit is for bringing in what is known of the control, so it
# has no default for one: control_generic() says that nothing is.
need_control <- function(arg) {
  stop(
    "Give `", arg, "`: what is known of the hydraulic control, such as ",
    "`control_channel_rect(width = 30)`; see ?controls. To say that ",
    "nothing is known of it, give `control_generic()`.",
    call. = FALSE
  )
}


# -- BaM, the sampler: installing and finding it -----------------------------

#' Install BaM
#'
#' Downloads BaM, the program that samples the posterior for
#' [rc_powerlaw_bayes()] and [rc_powerlaw2_bayes()], into R's folder for
#' this package's files (see [tools::R_user_dir()]). It is needed once,
#' and only for Bayesian fits. If BaM is already there, or the RBaM
#' package already knows of a copy, nothing is downloaded.
#'
#' The download is done by `RBaM::downloadBaM()`, from BaM's releases on
#' GitHub, and RBaM is told where the program is.
#'
#' `bam_available()` says whether Bayesian fits can run here: whether
#' the RBaM package is installed and BaM has been found. Use it to skip
#' code that needs them, as the examples of [rc_powerlaw_bayes()] do.
#'
#' @return `install_bam()`: the path to the BaM program, invisibly.
#'   `bam_available()`: `TRUE` or `FALSE`.
#' @examples
#' bam_available()
#' \dontrun{
#' install_bam()
#' }
#' @export
install_bam <- function() {
  rlang::check_installed("RBaM", reason = "to download and run BaM.")
  found <- bam_path()
  if (!is.null(found)) {
    message("BaM is already installed, at ", found)
    return(invisible(found))
  }
  folder <- tools::R_user_dir("CSHShydRometry", "data")
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  RBaM::downloadBaM(folder, quiet = TRUE)
  found <- bam_path()
  if (is.null(found)) {
    stop("BaM was downloaded, but its program was not found.", call. = FALSE)
  }
  message("BaM installed, at ", found)
  invisible(found)
}


# The BaM program: the copy RBaM has on record, else our own. `NULL` if
# neither is there.
bam_path <- function() {
  # RBaM::setPathToBaM() records its folder in this file
  record <- file.path(tools::R_user_dir("RBaM", "config"), "pathToBaM.txt")
  folders <- c(
    if (file.exists(record)) readLines(record, n = 1L, warn = FALSE),
    tools::R_user_dir("CSHShydRometry", "data")
  )
  exe <- file.path(path.expand(rep(folders, each = 2)), c("BaM", "BaM.exe"))
  exe <- exe[file.exists(exe)]
  if (length(exe)) exe[1]
}


#' @rdname install_bam
#' @export
bam_available <- function() {
  requireNamespace("RBaM", quietly = TRUE) && !is.null(bam_path())
}


# -- The fit, for one segment or two -----------------------------------------

#' The fit behind both Bayesian fitting functions
#'
#' @param discharge,stage,measurement_sd The gaugings and their
#'   measurement uncertainties, evaluated.
#' @param controls The hydraulic controls: one, or the lower and upper.
#' @param variance As given.
#' @param combine `NULL` for one segment, or how two combine.
#' @param fitter The calling function's name, which is also the fit's class.
#' @param n_draws,na_action,progress As given to the fitting function.
#' @return The fit.
#' @noRd
bayes_fit <- function(
  discharge,
  stage,
  measurement_sd,
  controls,
  variance,
  combine,
  fitter,
  n_draws,
  na_action,
  progress
) {
  n_draws <- checkmate::assert_count(n_draws, positive = TRUE, coerce = TRUE)
  checkmate::assert_flag(progress)
  checkmate::assert_numeric(discharge, min.len = 1L)
  checkmate::assert_numeric(stage, len = length(discharge))
  if (inherits(variance, "rc_variance") && variance$type == "power") {
    stop(
      "`var_power()` is not available in a Bayesian fit. Use ",
      "`var_const()`, `var_prop()` or `var_linear()`.",
      call. = FALSE
    )
  }
  given <- variance
  measurement_sd <- check_measurement_sd(measurement_sd, length(discharge))
  keep <- usable_gaugings(discharge, stage, measurement_sd, na_action)
  check_discharge(discharge[keep])
  variance <- resolve_variance(
    variance,
    keep = keep,
    fitter = fitter,
    measurement_sd = measurement_sd
  )
  gaugings <- data.frame(discharge = discharge[keep], stage = stage[keep])
  if (variance$type == "prop" && any(gaugings$discharge == 0)) {
    # exact, as in the least-squares fits: the likelihood sees to the
    # offset, and here a gauging with flow below one with none is refused
    no_flow_bound(gaugings$discharge, gaugings$stage)
  }
  two <- !is.null(combine)
  if (nrow(gaugings) < 2) {
    # priors can stand in for gaugings in the curve, but the scatter's are
    # flat: one gauging says nothing of how gaugings scatter
    stop(
      "A Bayesian fit needs at least 2 gaugings, to say anything of how ",
      "they scatter: there ", if (nrow(gaugings) == 1) "is " else "are ",
      nrow(gaugings), ".",
      call. = FALSE
    )
  }
  names <- if (two) c("a1", "b1", "c1", "a2", "b2", "k") else c("a", "b", "c")
  shape <- scatter_shape(variance)
  priors_used <- curve_priors(controls)
  scatter <- scatter_priors(shape)

  # BaM writes the power law as a (h - b)^c, with an activation stage k for
  # each control: its c is the exponent, here b, and its k is here the
  # lowest offset and the breakpoint.
  to_bam <- if (two) {
    c(k1 = "c1", a1 = "a1", c1 = "b1", k2 = "k", a2 = "a2", c2 = "b2")
  } else {
    c(k1 = "c", a1 = "a", c1 = "b")
  }
  start <- bayes_start(priors_used, gaugings, combine)
  known <- if (variance$type == "sum") variance$values
  bam_draws <- run_bam(
    gaugings,
    measurement_sd = if (!is.null(known)) sqrt(known),
    priors = stats::setNames(priors_used[to_bam], names(to_bam)),
    start = stats::setNames(start[to_bam], names(to_bam)),
    control_matrix = if (!two) {
      matrix(1)
    } else if (combine == "replace") {
      rbind(c(1, 0), c(0, 1))
    } else {
      rbind(c(1, 0), c(1, 1))
    },
    shape = shape,
    scatter = scatter,
    n_draws = n_draws,
    progress = progress
  )

  # BaM leaves a parameter held fixed out of its results
  bam_priors <- stats::setNames(priors_used[to_bam], names(to_bam))
  for (name in setdiff(names(to_bam), names(bam_draws))) {
    bam_draws[[name]] <- bam_priors[[name]]
  }
  # back to this package's names; BaM's derived offsets are its b's
  draws <- bam_draws[names(to_bam)]
  names(draws) <- to_bam
  if (two) {
    draws$c2 <- bam_draws$b2
    draws <- draws[c("a1", "b1", "c1", "a2", "b2", "c2", "k")]
  } else {
    draws <- draws[names]
  }
  # the scatter's parameters, by their names here: BaM's g1 is the
  # constant part of the standard deviation, and its g2 the fraction of
  # the flow
  from_bam <- c(sd = "Y1_g1", intercept = "Y1_g1", scale = "Y1_g2")
  draws[names(scatter)] <- bam_draws[from_bam[names(scatter)]]
  draws$log_posterior <- bam_draws$LogPost
  draws$chain <- bam_draws$chain
  draws <- tibble::as_tibble(draws)
  usable <- stats::complete.cases(draws) &
    rowSums(!vapply(draws, is.finite, logical(nrow(draws)))) == 0
  if (!all(usable)) {
    if (!any(usable)) {
      stop("BaM returned no usable draws.", call. = FALSE)
    }
    warning(
      sum(!usable), " of ", nrow(draws), " draws had parameters too ",
      "large to read, and were dropped.",
      call. = FALSE
    )
    draws <- draws[usable, ]
  }
  # the parameters sampled, by their columns in the draws: not those held
  # at a number
  all_priors <- c(priors_used, scatter)
  sampled <- names(all_priors)[!vapply(all_priors, is.numeric, logical(1))]
  diagnostics <- check_sampler(draws, sampled)

  mode <- as.list(draws[which.max(draws$log_posterior), ])
  pars <- if (two) {
    list(
      a = c(mode$a1, mode$a2),
      b = c(mode$b1, mode$b2),
      c = c(mode$c1, mode$c2),
      k = mode$k
    )
  } else {
    mode[names]
  }
  variance$scatter_sd <- unlist(draw_scatter(mode))
  object <- structure(
    list(
      call = sys.call(-1),
      gaugings = tibble::as_tibble(
        c(gaugings, if (!is.null(known)) list(measurement_sd = sqrt(known)))
      ),
      curve_parameters = pars,
      settings = list(
        controls = controls,
        combine = combine,
        variance = given
      ),
      variance = variance,
      priors = new_priors(c(priors_used, scatter)),
      draws = draws,
      diagnostics = diagnostics
    ),
    class = c(fitter, "rc_bayes", "rating_curve")
  )
  # the variance of each gauging at the posterior mode, for residuals
  mu <- bayes_curve(as.data.frame(mode), gaugings$stage, combine)[1, ]
  v <- scatter_at(variance$scatter_sd, mu)^2 + if (is.null(known)) 0 else known
  object$weights_used <- 1 / v
  object$rse <- 1
  object
}


# -- Where the sampler starts ------------------------------------------------

#' Starting values for the sampler
#'
#' The middle of each prior that says something. A flat or uniform prior
#' says little about where to start, and the sampler can wander for a long
#' time from the middle of a wide range, so those parameters start from
#' the least-squares fit of the same curve instead, where it is within the
#' prior's range. Failing that: an exponent from 5/3, a stage from the
#' gauged stages, and a coefficient from the gaugings its segment would
#' fit, given the other starting values. Starting values do not change
#' the posterior, only how soon the sampler finds it.
#'
#' @param priors Completed priors.
#' @param gaugings The gaugings.
#' @param combine `NULL`, `"replace"` or `"growing"`.
#' @return A named list of numbers, one per prior.
#' @noRd
bayes_start <- function(priors, gaugings, combine) {
  start <- lapply(priors, prior_middle)
  vague <- vapply(
    priors,
    function(p) {
      inherits(p, "rc_prior_flat") ||
        (inherits(p, "rc_prior") && p$family == "uniform")
    },
    logical(1)
  )
  ls <- if (any(vague)) least_squares_start(gaugings, combine)
  for (name in names(start)[vague]) {
    value <- ls[[name]]
    prior <- priors[[name]]
    inside <- !is.null(value) && is.finite(value) &&
      if (inherits(prior, "rc_prior_flat")) {
        !prior$positive || value > 0
      } else {
        value > prior$pars[["min"]] && value < prior$pars[["max"]]
      }
    if (inside) start[[name]] <- value
  }
  h <- gaugings$stage
  q <- gaugings$discharge
  span <- max(h) - min(h)
  fill <- function(name, value) {
    if (is.na(start[[name]])) start[[name]] <<- value
  }
  # the coefficient that puts a power law through the middle of gaugings
  through <- function(q, depth, b) {
    ok <- depth > 0 & q > 0
    if (!any(ok)) 1 else stats::median(q[ok] / depth[ok]^b)
  }
  if (is.null(combine)) {
    fill("b", 5 / 3)
    fill("c", min(h) - 0.1 * span)
    fill("a", through(q, h - start$c, start$b))
    return(start)
  }
  fill("b1", 5 / 3)
  fill("b2", 5 / 3)
  fill("c1", min(h) - 0.1 * span)
  fill("k", stats::median(h))
  below <- h < start$k
  fill("a1", through(q[below], h[below] - start$c1, start$b1))
  if (is.na(start$a2)) {
    lower <- start$a1 * pmax(h - start$c1, 0)^start$b1
    start$a2 <- if (combine == "growing") {
      through((q - lower)[!below], (h - start$k)[!below], start$b2)
    } else {
      # an offset halfway between the lower one and the breakpoint
      through(q[!below], h[!below] - (start$c1 + start$k) / 2, start$b2)
    }
  }
  start
}


# The least-squares estimates of the curve a Bayesian fit is to make, in
# its parameters, or NULL if that fit fails.
least_squares_start <- function(gaugings, combine) {
  tryCatch(
    suppressWarnings({
      fit <- if (is.null(combine)) {
        rc_powerlaw(gaugings$discharge, gaugings$stage, variance = "prop")
      } else {
        rc_powerlaw2(
          gaugings$discharge,
          gaugings$stage,
          combine = combine,
          variance = "prop"
        )
      }
      as.list(stats::coef(fit))
    }),
    error = function(e) NULL
  )
}


# -- Running BaM, and reading its draws --------------------------------------

#' Sample the posterior with BaM
#'
#' Writes BaM's configuration to a temporary folder, runs it, and reads
#' the draws back. BaM reports failure on the console only, and exits as
#' if it had succeeded, so success is judged by whether it left its
#' results.
#'
#' @param gaugings The gaugings.
#' @param measurement_sd Their standard uncertainties, or `NULL`.
#' @param priors,start Priors and starting values, named in BaM's terms
#'   and in its order.
#' @param control_matrix BaRatin's matrix of controls by stage range.
#' @param shape The remnant scatter: `"const"`, `"prop"` or `"linear"`.
#' @param scatter The priors of the scatter's parameters, from
#'   `scatter_priors()`.
#' @param n_draws,progress As given to the fitting function.
#' @return A data frame of draws, with BaM's column names.
#' @noRd
run_bam <- function(
  gaugings,
  measurement_sd,
  priors,
  start,
  control_matrix,
  shape,
  scatter,
  n_draws,
  progress
) {
  rlang::check_installed("RBaM", reason = "to fit a Bayesian rating curve.")
  if (!bam_available()) {
    stop(
      "BaM is not installed. Run `install_bam()` once.",
      call. = FALSE
    )
  }
  # BaM does not expand `~`, nor take relative paths
  workspace <- tempfile("bam_")
  dir.create(workspace)
  workspace <- normalizePath(workspace)
  on.exit(unlink(workspace, recursive = TRUE), add = TRUE)

  parameter <- function(name, prior, start) {
    if (inherits(prior, "rc_prior_flat")) {
      dist <- if (prior$positive) "FlatPrior+" else "FlatPrior"
      par <- NULL
    } else if (is.numeric(prior)) {
      dist <- "FIX"
      par <- NULL
    } else {
      dist <- bam_family(prior)
      par <- unname(prior$pars)
    }
    RBaM::parameter(name, init = start, prior.dist = dist, prior.par = par)
  }
  model <- RBaM::model(
    ID = "BaRatin",
    nX = 1,
    nY = 1,
    par = Map(parameter, names(priors), priors, start),
    xtra = RBaM::xtraModelInfo(object = control_matrix)
  )
  # The scatter starts small against the discharges, or in the middle of
  # its prior. BaM will not hold a parameter of the scatter fixed, so a
  # fixed one is instead confined to a sliver about its value.
  typical <- stats::median(abs(gaugings$discharge))
  scatter_parameter <- function(name, prior, start) {
    if (is.null(prior)) {
      return(NULL)
    }
    if (is.numeric(prior)) {
      prior <- prior_uniform(prior * (1 - 1e-6), prior * (1 + 1e-6))
    }
    if (!inherits(prior, "rc_prior_flat")) {
      start <- prior_middle(prior)
    }
    parameter(name, prior, start)
  }
  g1 <- scatter_parameter(
    "g1",
    scatter[[if (shape == "const") "sd" else "intercept"]],
    0.1 * typical
  )
  g2 <- scatter_parameter("g2", scatter[["scale"]], 0.1)
  remnant <- switch(
    shape,
    const = RBaM::remnantErrorModel(funk = "Constant", par = list(g1)),
    # BaM has no proportional scatter, and will not hold a parameter of
    # the scatter fixed: the linear form's constant is instead confined to
    # a sliver above zero, and read back as zero. The sliver stops short
    # of zero: a gauging of no flow that the curve fits has a density of
    # one over the constant, which would otherwise grow without limit.
    prop = RBaM::remnantErrorModel(
      funk = "Linear",
      par = list(
        RBaM::parameter(
          "g1",
          init = 7.5e-7 * typical,
          prior.dist = "Uniform",
          prior.par = c(5e-7, 1e-6) * typical
        ),
        g2
      )
    ),
    linear = RBaM::remnantErrorModel(funk = "Linear", par = list(g1, g2))
  )
  # RBaM writes the configuration; the program is run here, since RBaM's
  # runner cannot pass it a seed. The first fifth of each run is burnt
  # and one iteration in 160 of the rest kept, which is 200 iterations a
  # draw: BaM changes one parameter at a time, so draws closer together
  # are much alike. With priors that say something, the default 1000
  # draws in all are then worth about 700 independent ones (measured on
  # the Sauze fits of the documentation), and a fit takes 5 to 10
  # seconds, the runs side by side. Burning half, as
  # BaM does by default, gave a third fewer for the same time; the chains
  # start at the least-squares fit or the middle of the priors.
  thin <- 160
  burn <- 0.2
  per_chain <- n_draws
  # ponytail: every chain starts from the same values, and differs by its
  # seed. Starts spread over the priors would catch a posterior with
  # several modes, which chains from one start can all miss.
  # a folder for each chain, so that none can be read for another
  folders <- file.path(workspace, seq_len(n_chains))
  for (folder in folders) {
    dir.create(folder)
    RBaM::BaM(
      workspace = folder,
      mod = model,
      data = RBaM::dataset(
        X = data.frame(H = gaugings$stage),
        Y = data.frame(Q = gaugings$discharge),
        Yu = if (!is.null(measurement_sd)) data.frame(uQ = measurement_sd),
        data.dir = folder
      ),
      remnant = list(remnant),
      mcmc = RBaM::mcmcOptions(
        nAdapt = 100,
        nCycles = ceiling(per_chain * thin / (1 - burn) / 100)
      ),
      cook = RBaM::mcmcCooking(burn = burn, nSlim = thin),
      run = FALSE
    )
  }
  # BaM has its own random numbers, seeded here from R's
  run_chains(folders, sample.int(.Machine$integer.max, n_chains), progress)
  chains <- lapply(seq_len(n_chains), function(chain) {
    log <- file.path(folders[chain], "console.txt")
    results <- file.path(folders[chain], "Results_Cooking.txt")
    if (!file.exists(results)) {
      console <- if (file.exists(log)) trimws(readLines(log, warn = FALSE))
      from <- grep("FATAL ERROR", console)
      stop(
        "BaM did not return a posterior sample.",
        if (length(from)) {
          paste0(
            " It reported:\n",
            paste(console[from[1]:length(console)], collapse = "\n")
          )
        },
        call. = FALSE
      )
    }
    draws <- utils::read.table(results, header = TRUE)
    # a number too large for BaM's format comes back as text
    draws[] <- lapply(draws, function(x) suppressWarnings(as.numeric(x)))
    draws <- utils::tail(draws, per_chain)
    draws$chain <- chain
    draws
  })
  do.call(rbind, chains)
}


#' Run BaM once in each folder
#'
#' Side by side where the processx package is installed, which gives a
#' handle on each run; otherwise one after another. BaM writes how far its
#' sampling has got to a file as it goes, which the progress bar reads.
#'
#' @param folders The folder of each run, holding its configuration.
#' @param seeds A seed for each run.
#' @param progress Whether to show a progress bar.
#' @return Nothing: BaM leaves its results, and what it printed in
#'   `console.txt`, in each folder.
#' @noRd
run_chains <- function(folders, seeds, progress) {
  arguments <- function(i, quote = identity) {
    config <- file.path(folders[i], "Config_BaM.txt")
    c("--config", quote(config), "--seed", seeds[i])
  }
  logs <- file.path(folders, "console.txt")
  bar <- if (progress) utils::txtProgressBar(style = 3)
  on.exit(if (progress) close(bar), add = TRUE)
  # the share of its iterations each run has made, from BaM's own count
  done <- function(folder) {
    count <- tryCatch(
      scan(
        file.path(folder, "Config_MCMC.txt.monitor"),
        sep = "/",
        n = 2,
        quiet = TRUE
      ),
      error = function(e) NULL,
      warning = function(w) NULL
    )
    if (length(count) == 2 && count[2] > 0) count[1] / count[2] else 0
  }
  if (!side_by_side()) {
    for (i in seq_along(folders)) {
      system2(
        bam_path(),
        arguments(i, shQuote),
        stdout = logs[i],
        stderr = logs[i],
        input = " " # BaM waits for a key before it leaves
      )
      if (progress) utils::setTxtProgressBar(bar, i / length(folders))
    }
    return(invisible())
  }
  key <- tempfile()
  writeLines(" ", key)
  runs <- list()
  # should the fit be interrupted, BaM is not left running
  on.exit(for (run in runs) run$kill(), add = TRUE)
  on.exit(unlink(key), add = TRUE)
  # all at once, or two at a time where R CMD check limits the cores a
  # package may use, as CRAN's checks do
  limited <- !tolower(Sys.getenv("_R_CHECK_LIMIT_CORES_")) %in% c("", "false")
  at_once <- if (limited) 2L else length(folders)
  for (first in seq(1L, length(folders), by = at_once)) {
    batch <- first:min(first + at_once - 1L, length(folders))
    runs <- c(runs, lapply(batch, function(i) {
      processx::process$new(
        bam_path(),
        as.character(arguments(i)),
        stdin = key,
        stdout = logs[i],
        stderr = "2>&1"
      )
    }))
    while (any(vapply(runs, function(run) run$is_alive(), logical(1)))) {
      if (progress) {
        utils::setTxtProgressBar(bar, mean(vapply(folders, done, numeric(1))))
      }
      Sys.sleep(0.1)
    }
  }
  if (progress) utils::setTxtProgressBar(bar, 1)
  invisible()
}


# Whether BaM's runs can go side by side: with processx, which gives a
# handle on each. A function, so that tests can say no.
side_by_side <- function() {
  requireNamespace("processx", quietly = TRUE)
}


#' The scatter's two parts, in each draw
#'
#' @param draws The fit's draws, or a row of them as a list.
#' @return A list: `g1`, the constant part of the standard deviation, and
#'   `g2`, the fraction of the flow; zero where the scheme has no such
#'   part.
#' @noRd
draw_scatter <- function(draws) {
  part <- function(names) {
    have <- intersect(names, names(draws))
    if (length(have)) draws[[have]] else 0
  }
  list(g1 = part(c("sd", "intercept")), g2 = part("scale"))
}


# The sampler is run this many times, to see whether the runs agree.
n_chains <- 4L


# -- Whether the sampler converged -------------------------------------------

#' Whether the sampler settled
#'
#' Split R-hat and the effective sample size of Gelman et al. (2013,
#' Bayesian Data Analysis, 3rd ed., section 11.4-11.5), for one
#' parameter. Each chain is cut in two, so that a chain still drifting
#' disagrees with itself. R-hat compares the spread between the halves
#' with the spread within them, and is near 1 when they agree. The
#' effective sample size is the number of independent draws that would
#' say as much as these, which follow one another closely.
#'
#' @param x A matrix of draws: a row for each draw in order, a column for
#'   each chain.
#' @return `c(rhat = , ess = )`, or `NA`s for fewer than four draws a
#'   chain.
#' @noRd
sampler_check <- function(x) {
  # ponytail: the plain statistics, not the rank-normalised ones of
  # Vehtari et al. (2021), which a heavy-tailed posterior can need;
  # posterior::rhat() and ess_bulk() are the upgrade.
  half <- nrow(x) %/% 2
  if (half < 2) {
    return(c(rhat = NA_real_, ess = NA_real_))
  }
  first <- seq_len(half)
  x <- cbind(
    x[first, , drop = FALSE],
    x[nrow(x) - half + first, , drop = FALSE]
  )
  n <- nrow(x)
  within <- mean(apply(x, 2, stats::var))
  if (within == 0) {
    # a sampler that never moved
    return(c(rhat = Inf, ess = 0))
  }
  total <- (n - 1) / n * within + stats::var(colMeans(x))
  # the autocorrelation at each lag, from every half
  autocov <- apply(x, 2, function(chain) {
    stats::acf(chain, lag.max = n - 1, type = "covariance", plot = FALSE)$acf
  })
  rho <- 1 - (within - rowMeans(autocov) * n / (n - 1)) / total
  # summed in pairs of lags, for as long as the pairs are positive and
  # fall (Geyer, 1992)
  pairs <- rho[seq(1, n - 1, by = 2)] + rho[seq(2, n, by = 2)]
  stop_at <- match(TRUE, pairs < 0, nomatch = length(pairs) + 1)
  pairs <- cummin(pairs[seq_len(stop_at - 1)])
  c(
    rhat = sqrt(total / within),
    ess = n * ncol(x) / max(2 * sum(pairs) - 1, 1 / log10(n * ncol(x)))
  )
}


#' The check of every sampled parameter, and a warning if any fails
#'
#' @param draws The fit's draws, with their `chain`.
#' @param sampled The columns of `draws` that were sampled, not held
#'   fixed.
#' @return A tibble of each parameter's `rhat` and `ess`, after a warning
#'   if the sampler did not settle or left too few independent draws.
#' @noRd
check_sampler <- function(draws, sampled) {
  # chains of one length, should unusable draws have been dropped
  shortest <- min(table(draws$chain))
  by_chain <- lapply(split(draws[sampled], draws$chain), utils::tail, shortest)
  checks <- vapply(
    sampled,
    function(name) {
      sampler_check(vapply(by_chain, `[[`, numeric(shortest), name))
    },
    c(rhat = 0, ess = 0)
  )
  out <- tibble::tibble(
    parameter = sampled,
    rhat = checks["rhat", ],
    ess = checks["ess", ]
  )
  named <- function(which) {
    paste0("`", out$parameter[which], "`", collapse = ", ")
  }
  apart <- which(out$rhat > 1.05)
  few <- which(out$ess < 100)
  advice <- paste0(
    "Give priors for what is known of the river, raise `n_draws`, and ",
    "look at `plot_trace()`."
  )
  if (anyNA(out$rhat)) {
    warning(
      "There are too few draws to check whether the sampler settled. ",
      "Raise `n_draws`.",
      call. = FALSE
    )
  } else if (length(apart)) {
    warning(
      "The sampler has not settled: its separate runs disagree about ",
      named(apart), ". Do not rely on the estimates or the limits. ",
      advice,
      sprintf(
        " (Highest R-hat %.2f, where below 1.05 is wanted; fewest ",
        max(out$rhat)
      ),
      sprintf("independent draws %.0f.)", min(out$ess)),
      call. = FALSE
    )
  } else if (length(few)) {
    warning(
      sprintf(
        "The draws are worth only about %.0f independent ones for ",
        min(out$ess)
      ),
      named(few), ", too few to rely on the limits. ", advice,
      " (At least 100 are wanted.)",
      call. = FALSE
    )
  }
  out
}


# -- The curve of each draw, and predict() -----------------------------------

#' Evaluate the curve for each of a set of parameter values
#'
#' @param pars Data frame of parameters, a row for each set, named as the
#'   fit's `draws` are.
#' @param stage Stages.
#' @param combine `NULL` for one segment, or `"replace"` or `"growing"`.
#' @return A matrix of discharges: a row for each row of `pars`, a column
#'   for each stage.
#' @noRd
bayes_curve <- function(pars, stage, combine) {
  # a power law in each row's parameters, zero below its offset
  power <- function(a, b, c) {
    depth <- pmax(outer(-c, stage, `+`), 0)
    a * depth^b
  }
  if (is.null(combine)) {
    return(power(pars$a, pars$b, pars$c))
  }
  lower <- power(pars$a1, pars$b1, pars$c1)
  above <- outer(pars$k, stage, `<=`)
  upper <- power(pars$a2, pars$b2, pars$c2)
  if (combine == "growing") {
    lower + above * upper
  } else {
    ifelse(above, upper, lower)
  }
}


#' @rdname predict.rating_curve
#' @order 2
#' @export
predict.rc_bayes <- function(
  object,
  new_stage = NULL,
  ...,
  new_data = NULL,
  conflev = NULL,
  predlev = NULL,
  include_pred_sd = FALSE,
  new_measurement_sd = 0
) {
  if ("method" %in% names(match.call(expand.dots = FALSE)$...)) {
    stop(
      "A Bayesian fit has no `method` to choose: its limits come from ",
      "its posterior draws. Leave `method` out.",
      call. = FALSE
    )
  }
  rlang::check_dots_empty()
  checkmate::assert_flag(include_pred_sd)
  new_stage <- in_new_data(rlang::enquo(new_stage), new_data)
  new_measurement_sd <- in_new_data(
    rlang::enquo(new_measurement_sd),
    new_data
  )
  predict_rows(
    object,
    new_stage,
    conflev,
    predlev,
    include_pred_sd,
    dry = FALSE,
    new_measurement_sd = new_measurement_sd,
    compute = function(new_stage) {
      stage <- if (is.null(new_stage)) stage_grid(object) else new_stage
      checkmate::assert_numeric(stage, min.len = 1L, finite = TRUE)
      combine <- object$settings$combine
      draws <- object$draws
      mode <- draws[which.max(draws$log_posterior), ]
      out <- tibble::tibble(
        stage = stage,
        fit = bayes_curve(mode, stage, combine)[1, ]
      )
      if (is.null(conflev) && is.null(predlev) && !include_pred_sd) {
        return(out)
      }
      # the curve of every draw, and the scatter each draw gives about it
      mu <- bayes_curve(draws, stage, combine)
      if (!is.null(conflev)) {
        tail <- (1 - conflev) / 2
        limits <- apply(
          mu,
          2,
          stats::quantile,
          probs = c(tail, 1 - tail),
          names = FALSE
        )
        out$ci_lwr <- limits[1, ]
        out$ci_upr <- limits[2, ]
      }
      if (!is.null(predlev)) {
        limits <- bayes_prediction_limits(object, stage, predlev)
        out$pi_lwr <- limits$lwr
        out$pi_upr <- limits$upr
      }
      if (include_pred_sd) {
        g <- draw_scatter(draws)
        sd <- g$g1 + g$g2 * abs(mu)
        # of a mixture: the spread of the means, and the mean of the variances
        out$pred_sd <- sqrt(apply(mu, 2, stats::var) + colMeans(sd^2))
      }
      out
    }
  )
}


#' Prediction limits from the posterior draws
#'
#' Quantiles of the posterior predictive distribution of a gauging at each
#' stage: a normal distribution for each draw, about that draw's curve,
#' with that draw's scatter and the gauging's own measurement error.
#'
#' @param object A Bayesian fit.
#' @param stage Stages.
#' @param predlev The level.
#' @param m The measurement standard deviation of a gauging at each stage:
#'   one, or one for each stage. `NA` gives limits of `NA`.
#' @return A list of the limits, `lwr` and `upr`.
#' @noRd
bayes_prediction_limits <- function(object, stage, predlev, m = 0) {
  m <- rep_len(m, length(stage))
  known <- !is.na(m)
  draws <- object$draws
  mu <- bayes_curve(draws, stage[known], object$settings$combine)
  g <- draw_scatter(draws)
  sd <- sqrt((g$g1 + g$g2 * abs(mu))^2 + rep(m[known]^2, each = nrow(mu)))
  tail <- (1 - predlev) / 2
  lwr <- upr <- rep(NA_real_, length(stage))
  lwr[known] <- mixture_quantile(mu, sd, tail)
  upr[known] <- mixture_quantile(mu, sd, 1 - tail)
  list(lwr = lwr, upr = upr)
}


#' A quantile of an equal mixture of normal distributions
#'
#' The posterior predictive distribution of a gauging at a stage is a
#' mixture: a normal distribution for each draw, about that draw's curve.
#' Its quantile has no formula, and is found by bisection, for every stage
#' at once. Exact up to the tolerance, so the limits do not flicker as
#' simulated ones would.
#'
#' @param mu,sd Matrices of means and standard deviations: a row for each
#'   draw, a column for each stage.
#' @param p The probability.
#' @return The quantile at each stage.
#' @noRd
mixture_quantile <- function(mu, sd, p) {
  reach <- stats::qnorm(1 - min(p, 1 - p) / 2) + 1
  lo <- apply(mu - reach * sd, 2, min)
  hi <- apply(mu + reach * sd, 2, max)
  for (i in 1:50) {
    mid <- (lo + hi) / 2
    at <- matrix(mid, nrow(mu), ncol(mu), byrow = TRUE)
    below <- colMeans(stats::pnorm(at, mu, sd)) < p
    lo[below] <- mid[below]
    hi[!below] <- mid[!below]
  }
  (lo + hi) / 2
}
