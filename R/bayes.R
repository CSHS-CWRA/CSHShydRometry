# Bayesian power-law fits. The sampling is done by BaM, the engine behind
# BaRatin, through the RBaM package; everything after it is done here, from
# the posterior draws kept on the fit.

#' Fit a power-law rating curve by Bayesian inference
#'
#' `rc_powerlaw_bayes()` fits the single power law of [rc_powerlaw()], and
#' `rc_powerlaw2_bayes()` the two-segment curve of
#' [rc_powerlaw2()], by Bayesian inference: what is known of the
#' river's hydraulic controls goes in as priors, and the gaugings update
#' them. This is the BaRatin method (Le Coz et al., 2014). Where gaugings
#' are few, or the curve must reach beyond them, the priors carry
#' information that a least-squares fit has no way to use.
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
#' scatter that is estimated, with a flat prior on its parameters, and
#' the sum of [var_spec()] and one of them where the gaugings come with
#' uncertainties of their own, such as
#' `var_spec(uncertainty_sd^2) + var_linear()`, which is BaRatin's usual
#' error model. The variances given to `var_spec()` are taken as they
#' are, not as relative. [var_power()] is not available, nor is
#' [var_spec()] alone.
#'
#' @section What to check:
#' The posterior is sampled by Markov chain Monte Carlo, in one chain.
#' The sampling is not checked for convergence. Plot the draws in
#' `fit$draws` against their row number: each parameter should wander
#' about a steady level, with no drift. Vague priors on a two-segment
#' curve are the usual cause of trouble. Packages for the purpose, such
#' as posterior and coda, have formal checks, and take the draws as they
#' are; separate fits serve as separate chains.
#'
#' @inheritParams rc_powerlaw2
#' @param priors Priors for the curve's parameters, from [priors_1seg()]
#'   or [priors_2seg()], or a named list; see [priors]. Any left out get
#'   a default, named in a message.
#' @param n_draws How many draws of the posterior to keep. The sampler
#'   runs 20 iterations for each: the first half are discarded, and one
#'   in ten of the rest kept. The sampling is random: call [set.seed()]
#'   first for a fit that can be reproduced.
#' @param combine How the two segments combine above the breakpoint:
#'   `"replace"` (the default) or `"growing"`. See "The curve".
#' @param variance How the variance of the gaugings about the curve is
#'   modelled. See "The scatter".
#' @return An object of class `c("rc_powerlaw_bayes", "rc_bayes",
#'   "rating_curve")` or `c("rc_powerlaw2_bayes", "rc_bayes",
#'   "rating_curve")`; see [rating_curve] for its contents.
#'   `curve_parameters` holds the parameters at the posterior mode: the
#'   draw with the highest posterior density. Beyond the usual elements:
#'
#'   * `draws`: a tibble of the posterior draws, one row each, with a
#'     column for each parameter of the curve; `g1` and `g2`, the scatter's
#'     standard deviation being `g1 + g2 * discharge`; and
#'     `log_posterior`.
#'   * `priors`: the priors used, defaults included.
#'
#'   The estimated scatter at the posterior mode is in
#'   `fit$variance$scatter_sd`.
#' @references Le Coz, J., Renard, B., Bonnifait, L., Branger, F. and
#'   Le Boursicaud, R. (2014). Combining hydraulic knowledge and uncertain
#'   gaugings in the estimation of hydrometric rating curves: A Bayesian
#'   approach. *Journal of Hydrology*, 509, 573-587.
#'   \doi{10.1016/j.jhydrol.2013.11.016}
#' @seealso [priors] and [controls] for the priors;
#'   [predict()][predict.rating_curve] for discharge at given stages, with
#'   credible and prediction limits.
#' @examplesIf CSHShydRometry:::bam_available()
#' sauze <- sauze()
#'
#' # Suppose a riffle about 9 m wide controls low flows, and the main
#' # channel takes over at about 1 m. (These dimensions are made up, to
#' # show the functions; they are not a survey of the Ardeche.)
#' priors <- priors_2seg(
#'   lower = control_weir_rect(
#'     activation = elicit(-1.5, 0, family = "normal"),
#'     width = elicit(6, 12, family = "normal")
#'   ),
#'   upper = control_channel_rect(
#'     activation = elicit(0, 2, family = "normal"),
#'     width = elicit(25, 40, family = "normal"),
#'     slope = elicit(0.0005, 0.002, family = "normal"),
#'     roughness = elicit(15, 35, family = "normal")
#'   )
#' )
#' fit <- rc_powerlaw2_bayes(
#'   discharge,
#'   stage,
#'   data = sauze,
#'   priors = priors,
#'   variance = var_spec(sauze$uncertainty_sd^2) + var_linear()
#' )
#' coef(fit)
#' predict(fit, new_stage = c(0, 2, 5), conflev = 0.95, predlev = 0.95)
#' @export
rc_powerlaw_bayes <- function(
  discharge,
  stage,
  ...,
  data = NULL,
  priors = priors_1seg(),
  variance = var_const(),
  n_draws = 500
) {
  rlang::check_dots_empty()
  checkmate::assert_data_frame(data, null.ok = TRUE)
  discharge <- rlang::eval_tidy(rlang::enquo(discharge), data)
  stage <- rlang::eval_tidy(rlang::enquo(stage), data)
  bayes_fit(
    discharge,
    stage,
    priors = priors,
    variance = variance,
    combine = NULL,
    fitter = "rc_powerlaw_bayes",
    n_draws = n_draws
  )
}


#' @rdname rc_powerlaw_bayes
#' @export
rc_powerlaw2_bayes <- function(
  discharge,
  stage,
  ...,
  data = NULL,
  priors = priors_2seg(),
  combine = c("replace", "growing"),
  variance = var_const(),
  n_draws = 500
) {
  rlang::check_dots_empty()
  checkmate::assert_data_frame(data, null.ok = TRUE)
  discharge <- rlang::eval_tidy(rlang::enquo(discharge), data)
  stage <- rlang::eval_tidy(rlang::enquo(stage), data)
  if (identical(combine, "add")) {
    stop(
      "`combine = \"add\"` is not available in a Bayesian fit: BaM cannot ",
      "fit a lower segment held at its discharge at the breakpoint. Use ",
      "\"growing\", in which it goes on rising.",
      call. = FALSE
    )
  }
  bayes_fit(
    discharge,
    stage,
    priors = priors,
    variance = variance,
    combine = rlang::arg_match(combine),
    fitter = "rc_powerlaw2_bayes",
    n_draws = n_draws
  )
}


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
#' @return The path to the BaM program, invisibly.
#' @examples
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
  folders <- c(
    # RBaM keeps its folder in its own namespace, unexported
    if (requireNamespace("RBaM", quietly = TRUE)) {
      get0(".BAM_PATH", envir = asNamespace("RBaM"), inherits = FALSE)
    },
    tools::R_user_dir("CSHShydRometry", "data")
  )
  exe <- file.path(path.expand(rep(folders, each = 2)), c("BaM", "BaM.exe"))
  exe <- exe[file.exists(exe)]
  if (length(exe)) exe[1]
}


# Whether Bayesian fits can run, for examples and tests.
bam_available <- function() {
  requireNamespace("RBaM", quietly = TRUE) && !is.null(bam_path())
}


#' The fit behind both Bayesian fitting functions
#'
#' @param discharge,stage The gaugings, evaluated.
#' @param priors,variance As given.
#' @param combine `NULL` for one segment, or how two combine.
#' @param fitter The calling function's name, which is also the fit's class.
#' @return The fit.
#' @noRd
bayes_fit <- function(
  discharge,
  stage,
  priors,
  variance,
  combine,
  fitter,
  n_draws
) {
  n_draws <- checkmate::assert_count(n_draws, positive = TRUE, coerce = TRUE)
  checkmate::assert_numeric(discharge, min.len = 1L)
  checkmate::assert_numeric(stage, len = length(discharge))
  if (inherits(variance, "rc_variance") &&
    variance$type %in% c("power", "spec")) {
    stop(
      if (variance$type == "power") {
        "`var_power()` is not available in a Bayesian fit. "
      } else {
        paste0(
          "`var_spec()` alone is not available in a Bayesian fit: add the ",
          "scatter to estimate beside it, as in ",
          "`var_spec(values) + var_linear()`. "
        )
      },
      "Use `var_const()`, `var_prop()` or `var_linear()`, alone or added ",
      "to `var_spec()`.",
      call. = FALSE
    )
  }
  given <- variance
  variance <- resolve_variance(
    variance,
    keep = stats::complete.cases(discharge, stage),
    fitter = fitter
  )
  qh <- drop_incomplete(discharge, stage)
  two <- !is.null(combine)
  if (nrow(qh) < if (two) 7 else 4) {
    stop("Too few gaugings to fit this curve.", call. = FALSE)
  }
  names <- if (two) c("a1", "b1", "c1", "a2", "b2", "k") else c("a", "b", "c")
  priors_used <- complete_priors(priors, names)

  # BaM writes the power law as a (h - b)^c, with an activation stage k for
  # each control: its c is the exponent, here b, and its k is here the
  # lowest offset and the breakpoint.
  to_bam <- if (two) {
    c(k1 = "c1", a1 = "a1", c1 = "b1", k2 = "k", a2 = "a2", c2 = "b2")
  } else {
    c(k1 = "c", a1 = "a", c1 = "b")
  }
  start <- bayes_start(priors_used, qh, combine)
  shape <- scatter_shape(variance)
  known <- if (variance$type == "sum") variance$values
  bam_draws <- run_bam(
    qh,
    discharge_sd = if (!is.null(known)) sqrt(known),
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
    n_draws = n_draws
  )

  # back to this package's names; BaM's derived offsets are its b's
  draws <- bam_draws[names(to_bam)]
  names(draws) <- to_bam
  if (two) {
    draws$c2 <- bam_draws$b2
    draws <- draws[c("a1", "b1", "c1", "a2", "b2", "c2", "k")]
  } else {
    draws <- draws[names]
  }
  draws$g1 <- if (shape == "prop") 0 else bam_draws$Y1_g1
  draws$g2 <- if (shape == "const") 0 else bam_draws$Y1_g2
  draws$log_posterior <- bam_draws$LogPost
  draws <- tibble::as_tibble(draws)
  if (two && inherits(priors_used$k, "rc_prior_flat")) {
    outside <- mean(draws$k < min(qh$stage) | draws$k > max(qh$stage))
    if (outside > 0) {
      warning(
        sprintf(
          paste(
            "The breakpoint is outside the gauged stages in %.0f%% of the",
            "draws: the gaugings do not locate it, and its flat prior does",
            "not either, so the fit is not reliable. Give a prior for `k`."
          ),
          100 * outside
        ),
        call. = FALSE
      )
    }
  }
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
  variance$scatter_sd <- c(g1 = mode$g1, g2 = mode$g2)
  object <- structure(
    list(
      gaugings = tibble::as_tibble(qh),
      curve_parameters = pars,
      settings = list(priors = priors, combine = combine, variance = given),
      variance = variance,
      priors = new_priors(priors_used),
      draws = draws
    ),
    class = c(fitter, "rc_bayes", "rating_curve")
  )
  # the variance of each gauging at the posterior mode, for residuals
  mu <- bayes_curve(as.data.frame(mode), qh$stage, combine)[1, ]
  v <- scatter_at(variance$scatter_sd, mu)^2 + if (is.null(known)) 0 else known
  object$weights_used <- 1 / v
  object$rse <- 1
  object
}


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
#' @param qh The gaugings.
#' @param combine `NULL`, `"replace"` or `"growing"`.
#' @return A named list of numbers, one per prior.
#' @noRd
bayes_start <- function(priors, qh, combine) {
  start <- lapply(priors, prior_middle)
  vague <- vapply(
    priors,
    function(p) {
      inherits(p, "rc_prior_flat") ||
        (inherits(p, "rc_prior") && p$family == "uniform")
    },
    logical(1)
  )
  ls <- if (any(vague)) least_squares_start(qh, combine)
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
  h <- qh$stage
  q <- qh$discharge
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
least_squares_start <- function(qh, combine) {
  tryCatch(
    suppressWarnings({
      if (is.null(combine)) {
        fit <- rc_powerlaw(qh$discharge, qh$stage, variance = "prop")
        as.list(stats::coef(fit))
      } else {
        fit <- rc_powerlaw2(
          qh$discharge,
          qh$stage,
          combine = combine,
          variance = "prop"
        )
        th <- as.list(stats::coef(fit))
        if (combine == "replace") {
          # the coefficient that makes the segments meet at the breakpoint
          th$a2 <- th$a1 * (th$k - th$c1)^th$b1 / (th$k - th$c2)^th$b2
        }
        th
      }
    }),
    error = function(e) NULL
  )
}


#' Sample the posterior with BaM
#'
#' Writes BaM's configuration to a temporary folder, runs it, and reads
#' the draws back. BaM reports failure on the console only, and exits as
#' if it had succeeded, so success is judged by whether it left its
#' results.
#'
#' @param qh The gaugings.
#' @param discharge_sd Their standard uncertainties, or `NULL`.
#' @param priors,start Priors and starting values, named in BaM's terms
#'   and in its order.
#' @param control_matrix BaRatin's matrix of controls by stage range.
#' @param shape The remnant scatter: `"const"`, `"prop"` or `"linear"`.
#' @return A data frame of draws, with BaM's column names.
#' @noRd
run_bam <- function(
  qh,
  discharge_sd,
  priors,
  start,
  control_matrix,
  shape,
  n_draws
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
  data <- RBaM::dataset(
    X = data.frame(H = qh$stage),
    Y = data.frame(Q = qh$discharge),
    Yu = if (!is.null(discharge_sd)) data.frame(uQ = discharge_sd),
    data.dir = workspace
  )
  # flat priors on the scatter, started small against the discharges
  typical <- stats::median(abs(qh$discharge))
  g1 <- RBaM::parameter("g1", init = 0.1 * typical, prior.dist = "FlatPrior+")
  g2 <- RBaM::parameter("g2", init = 0.1, prior.dist = "FlatPrior+")
  remnant <- switch(
    shape,
    const = RBaM::remnantErrorModel(funk = "Constant", par = list(g1)),
    # BaM has no proportional scatter, and will not hold a parameter of
    # the scatter fixed: the linear form's constant is instead confined to
    # a sliver above zero, and read back as zero.
    prop = RBaM::remnantErrorModel(
      funk = "Linear",
      par = list(
        RBaM::parameter(
          "g1",
          init = 5e-7 * typical,
          prior.dist = "Uniform",
          prior.par = c(0, 1e-6 * typical)
        ),
        g2
      )
    ),
    linear = RBaM::remnantErrorModel(funk = "Linear", par = list(g1, g2))
  )
  # RBaM writes the configuration; the program is run here, since RBaM's
  # runner cannot pass it a seed. Half the iterations are burnt and one
  # in ten kept, so a cycle of 100 iterations leaves 5 draws.
  RBaM::BaM(
    workspace = workspace,
    mod = model,
    data = data,
    remnant = list(remnant),
    mcmc = RBaM::mcmcOptions(nAdapt = 100, nCycles = ceiling(n_draws / 5)),
    cook = RBaM::mcmcCooking(burn = 0.5, nSlim = 10),
    run = FALSE
  )
  log <- file.path(workspace, "console.txt")
  system2(
    bam_path(),
    c(
      "--config",
      shQuote(file.path(workspace, "Config_BaM.txt")),
      # BaM has its own random numbers, seeded here from R's
      "--seed",
      sample.int(.Machine$integer.max, 1L)
    ),
    stdout = log,
    stderr = log,
    input = " " # BaM waits for a key when it fails
  )
  results <- file.path(workspace, "Results_Cooking.txt")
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
  utils::tail(draws, n_draws)
}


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
#' @export
predict.rc_bayes <- function(
  object,
  ...,
  new_stage = NULL,
  conflev = NULL,
  predlev = NULL,
  pred_sd = FALSE
) {
  rlang::check_dots_empty()
  checkmate::assert_flag(pred_sd)
  checkmate::assert_number(conflev, null.ok = TRUE, lower = 0, upper = 1)
  checkmate::assert_number(predlev, null.ok = TRUE, lower = 0, upper = 1)
  if (anyNA(new_stage)) {
    return(predict_at_present(
      new_stage,
      conflev,
      predlev,
      pred_sd = pred_sd,
      compute = function(stage) {
        stats::predict(
          object,
          new_stage = stage,
          conflev = conflev,
          predlev = predlev,
          pred_sd = pred_sd
        )
      }
    ))
  }
  stage <- if (is.null(new_stage)) stage_grid(object) else new_stage
  checkmate::assert_numeric(stage, min.len = 1L, finite = TRUE)
  combine <- object$settings$combine
  draws <- object$draws
  mode <- draws[which.max(draws$log_posterior), ]
  out <- tibble::tibble(
    stage = stage,
    fit = bayes_curve(mode, stage, combine)[1, ]
  )
  if (is.null(conflev) && is.null(predlev) && !pred_sd) {
    return(out)
  }
  # the curve of every draw, and the scatter each draw gives about it
  mu <- bayes_curve(draws, stage, combine)
  if (!is.null(conflev)) {
    tail <- (1 - conflev) / 2
    limits <- apply(mu, 2, stats::quantile, probs = c(tail, 1 - tail), names = FALSE)
    out$ci_lwr <- limits[1, ]
    out$ci_upr <- limits[2, ]
  }
  if (!is.null(predlev) || pred_sd) {
    sd <- draws$g1 + draws$g2 * abs(mu)
    if (!is.null(predlev)) {
      tail <- (1 - predlev) / 2
      out$pi_lwr <- mixture_quantile(mu, sd, tail)
      out$pi_upr <- mixture_quantile(mu, sd, 1 - tail)
    }
    if (pred_sd) {
      # of a mixture: the spread of the means, and the mean of the variances
      out$pred_sd <- sqrt(apply(mu, 2, stats::var) + colMeans(sd^2))
    }
  }
  out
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
