# Priors for the Bayesian fits: distributions, their elicitation, and
# their assembly into the priors of a curve. The hydraulic controls, which
# turn what is known of a channel or weir into priors, are in controls.R.

#' Priors for Bayesian rating curves
#'
#' The Bayesian fitting functions, [rc_powerlaw_bayes()] and
#' [rc_powerlaw2_bayes()], take a prior for the curve: a hydraulic
#' control, whose own arguments are priors; see [controls]. Each of
#' those is one of:
#'
#' * a distribution: `prior_normal()`, `prior_lognormal()` or
#'   `prior_uniform()`, or what [elicit()] returns;
#' * a single number, to hold the parameter fixed at it;
#' * `prior_flat()`, for no information: every value is as likely as any
#'   other, or with `positive = TRUE`, every positive value.
#'
#' @section Defaults:
#' The defaults are those of the arguments, and are deliberately vague:
#' they are [control_generic()]'s. The fit names the parameters of the
#' curve left at their defaults, in a message.
#'
#' @section The scatter:
#' The scatter of the gaugings about the curve has parameters too. Their
#' priors are flat over the positive numbers, and cannot yet be changed:
#' nothing is assumed of how much the gaugings scatter. A fit records
#' them with the curve's priors, in `fit$priors`, by the names of the
#' standard deviation they give a gauging: `sd` under [var_const()];
#' `scale` under [var_prop()], where it is `scale * discharge`; and
#' `intercept` and `scale` under [var_linear()], where it is
#' `intercept + scale * discharge`.
#'
#' @section The breakpoint needs a prior:
#' [rc_powerlaw2_bayes()] refuses a flat prior for the breakpoint, the
#' `activation` of its upper control. A flat prior says every stage is as
#' likely as the next, without limit. Above the highest gauging, or below
#' the lowest, the gaugings say nothing of the breakpoint either, so
#' every stage out to infinity stays as probable as the next, and the
#' sampler wanders off. No other way of writing the curve avoids this.
#' Any prior with limits will do, however wide: `prior_uniform(0.5, 3)`
#' from the height of the banks, say. It also lets the breakpoint lie
#' beyond the gaugings, where the fit returns that prior, as it should.
#'
#' @param positive Whether the flat prior covers the positive numbers
#'   only.
#' @param mean,sd The mean and standard deviation of a normal prior.
#' @param meanlog,sdlog The mean and standard deviation of the logarithm,
#'   for a lognormal prior; its median is `exp(meanlog)`.
#' @param min,max The limits of a uniform prior.
#' @param x A set of priors, or a prior.
#' @param ... Ignored.
#' @return `prior_normal()`, `prior_lognormal()` and `prior_uniform()` return
#'   an object of class `"rc_prior"`, a list of the `family` and its
#'   parameters, `pars`. `prior_flat()` returns an object of class
#'   `"rc_prior_flat"`.
#' @seealso [controls], [elicit()]
#' @examples
#' prior_normal(1.67, 0.025)
#' prior_uniform(0, 4)
#' prior_flat(positive = TRUE)
#'
#' # a control's arguments are priors
#' control_generic(exponent = prior_normal(1.67, 0.025))
#' @name priors
NULL


#' @rdname priors
#' @export
prior_flat <- function(positive = FALSE) {
  checkmate::assert_flag(positive)
  structure(list(positive = positive), class = "rc_prior_flat")
}


#' @rdname priors
#' @export
prior_normal <- function(mean, sd) {
  checkmate::assert_number(mean, finite = TRUE)
  checkmate::assert_number(sd, finite = TRUE)
  if (sd <= 0) stop("`sd` must be positive.", call. = FALSE)
  new_prior("normal", c(mean = mean, sd = sd))
}


#' @rdname priors
#' @export
prior_lognormal <- function(meanlog, sdlog) {
  checkmate::assert_number(meanlog, finite = TRUE)
  checkmate::assert_number(sdlog, finite = TRUE)
  if (sdlog <= 0) stop("`sdlog` must be positive.", call. = FALSE)
  new_prior("lognormal", c(meanlog = meanlog, sdlog = sdlog))
}


#' @rdname priors
#' @export
prior_uniform <- function(min, max) {
  checkmate::assert_number(min, finite = TRUE)
  checkmate::assert_number(max, finite = TRUE)
  if (max <= min) stop("`max` must be above `min`.", call. = FALSE)
  new_prior("uniform", c(min = min, max = max))
}


# A distribution as a prior: its family and named parameters. These are
# the families of BaM's that suit a rating curve's parameters.
new_prior <- function(family, pars) {
  structure(list(family = family, pars = pars), class = "rc_prior")
}


#' @rdname priors
#' @export
print.rc_prior <- function(x, ...) {
  cat("Prior: ", prior_label(x), "\n", sep = "")
  if (!is.null(x$stated)) {
    # from elicit(): the percentiles asked for, and those it has
    probs <- as.numeric(names(x$stated))
    fitted <- switch(
      x$family,
      normal = stats::qnorm(probs, x$pars[[1]], x$pars[[2]]),
      lognormal = stats::qlnorm(probs, x$pars[[1]], x$pars[[2]])
    )
    rows <- rbind(stated = x$stated, fitted = fitted)
    colnames(rows) <- paste0(100 * probs, "%")
    print(signif(rows, 3))
  }
  invisible(x)
}


#' @rdname priors
#' @export
print.rc_prior_flat <- print.rc_prior


# The mean and standard deviation of a distribution given as a prior.
prior_moments <- function(x) {
  p <- unname(x$pars)
  switch(
    x$family,
    normal = c(mean = p[1], sd = p[2]),
    lognormal = c(
      mean = exp(p[1] + p[2]^2 / 2),
      sd = exp(p[1] + p[2]^2 / 2) * sqrt(expm1(p[2]^2))
    ),
    uniform = c(mean = (p[1] + p[2]) / 2, sd = (p[2] - p[1]) / sqrt(12))
  )
}


#' @rdname priors
#' @export
print.rc_priors <- function(x, ...) {
  cat("Priors:\n")
  labels <- vapply(unclass(x), prior_label, character(1))
  cat(sprintf("  %s %s\n", format(names(labels)), labels), sep = "")
  invisible(x)
}


# A set of priors: a named list. A parameter left out, or removed by
# setting it to NULL, gets its default when the priors are used.
new_priors <- function(x) {
  structure(x, class = "rc_priors")
}


# Checks a prior, and returns it unchanged.
check_prior <- function(x, name) {
  ok <- inherits(x, "rc_prior_flat") ||
    checkmate::test_number(x, finite = TRUE) ||
    inherits(x, "rc_prior")
  if (!ok) {
    stop(
      "The prior for `", name, "` must be a normal, lognormal or uniform ",
      "distribution (as from `prior_normal()` or `elicit()`), a ",
      "single number or `prior_flat()`.",
      call. = FALSE
    )
  }
  x
}


# BaM's name for a prior's family.
bam_family <- function(x) {
  switch(
    x$family,
    normal = "Gaussian",
    lognormal = "LogNormal",
    uniform = "Uniform"
  )
}


# A prior in words.
prior_label <- function(x) {
  if (inherits(x, "rc_prior_flat")) {
    return(if (x$positive) "flat, positive" else "flat")
  }
  if (is.numeric(x)) {
    return(sprintf("fixed at %s", format(x, digits = 4)))
  }
  pars <- zapsmall(x$pars)
  sprintf(
    "%s(%s)",
    c(normal = "Normal", lognormal = "Lognormal", uniform = "Uniform")[[
      x$family
    ]],
    paste0(names(pars), " = ", format(pars, digits = 4), collapse = ", ")
  )
}


# The middle of a prior, to start the sampler from; NA for a flat prior.
prior_middle <- function(x) {
  if (inherits(x, "rc_prior_flat")) {
    return(NA_real_)
  }
  if (is.numeric(x)) {
    return(x)
  }
  switch(
    x$family,
    normal = x$pars[["mean"]],
    lognormal = exp(x$pars[["meanlog"]]),
    uniform = mean(x$pars)
  )
}


#' The priors of a curve's parameters, from its controls
#'
#' @param controls A list of one control, or of the lower and the upper,
#'   named by the fit's arguments.
#' @return A list of priors named as `coef()` names the parameters, after
#'   a message naming those left at their defaults.
#' @noRd
curve_priors <- function(controls) {
  for (arg in names(controls)) {
    if (!inherits(controls[[arg]], "rc_control")) {
      stop(
        "`", arg, "` must be a hydraulic control, such as ",
        "`control_generic()`; see ?controls.",
        call. = FALSE
      )
    }
  }
  parts <- c("coefficient", "exponent", "activation")
  out <- unlist(lapply(unname(controls), `[`, parts), recursive = FALSE)
  names(out) <- if (length(controls) == 2L) {
    c("a1", "b1", "c1", "a2", "b2", "k")
  } else {
    c("a", "b", "c")
  }
  blank <- rep(control_generic()[parts], length(controls))
  defaulted <- names(out)[mapply(identical, out, blank)]
  if (length(defaulted)) {
    message(
      "Default priors used:\n",
      paste0(
        sprintf(
          "  %s %s\n",
          format(defaulted),
          vapply(out[defaulted], prior_label, character(1))
        ),
        collapse = ""
      ),
      "Give your own where you can; see ?controls."
    )
  }
  out
}


#' The priors of the scatter's parameters
#'
#' Flat over the positive numbers. They are not the user's to give yet;
#' they are listed so that a fit records every prior it used.
#'
#' @param shape The scatter: `"const"`, `"prop"` or `"linear"`.
#' @return A list of the priors the shape has: `sd`; or `scale`; or
#'   `intercept` and `scale`.
#' @noRd
scatter_priors <- function(shape) {
  flat <- prior_flat(positive = TRUE)
  switch(
    shape,
    const = list(sd = flat),
    prop = list(scale = flat),
    linear = list(intercept = flat, scale = flat)
  )
}


#' Turn what you know of a quantity into a distribution
#'
#' Finds the distribution of a given family whose percentiles are the
#' values given: by default, a value the quantity is unlikely to be below
#' (its 5th percentile) and one it is unlikely to be above (its 95th).
#' Use it for the priors of a Bayesian fit ([priors]) and for the
#' quantities describing a hydraulic control ([controls]).
#'
#' With `lower` and `upper` alone, the distribution matches both exactly.
#' With `middle` as well, three values are asked of a family with two
#' parameters, so they cannot all be matched in general: the distribution
#' is the one that gives the four intervals the values cut the line into
#' probabilities closest to those stated, by maximum likelihood, and a
#' message gives its percentiles if they are noticeably off. This favours
#' agreement where the probability is: an outer value gives way before
#' the middle one does. A `middle` far from halfway between
#' `lower` and `upper` suggests a skewed family, such as `"lognormal"`.
#'
#' @param lower,upper Values of the quantity at the first and last of
#'   `levels`.
#' @param middle Optionally, its value at the middle one.
#' @param ... Not used: the arguments after it must be named.
#' @param family The family of the distribution: `"normal"` or
#'   `"lognormal"`. It has no default.
#' @param levels The three percentiles that `lower`, `middle` and
#'   `upper` stand for, as probabilities.
#' @return A prior, as from [prior_normal()] or [prior_lognormal()]. It
#'   prints with the percentiles you stated, and the ones it has beneath
#'   them: the same, unless three were asked of it.
#' @examples
#' # a channel between 60 and 90 m wide, with 90% probability
#' elicit(60, 90, family = "normal")
#'
#' # the same as a range you are 95% sure of
#' elicit(60, 90, levels = c(0.025, 0.5, 0.975), family = "normal")
#'
#' # a roughness most likely near 25, but possibly much higher
#' elicit(15, 60, middle = 25, family = "lognormal")
#' @export
elicit <- function(
  lower,
  upper,
  ...,
  family,
  middle = NULL,
  levels = c(0.05, 0.5, 0.95)
) {
  rlang::check_dots_empty()
  family <- rlang::arg_match(family, c("normal", "lognormal"))
  checkmate::assert_number(lower, finite = TRUE)
  checkmate::assert_number(upper, finite = TRUE, lower = lower)
  checkmate::assert_number(middle, null.ok = TRUE, lower = lower, upper = upper)
  checkmate::assert_numeric(
    levels,
    len = 3,
    lower = 0,
    upper = 1,
    sorted = TRUE,
    unique = TRUE,
    any.missing = FALSE
  )
  if (upper <= lower || levels[1] <= 0 || levels[3] >= 1) {
    stop(
      "`upper` must be above `lower`, and `levels` strictly between ",
      "0 and 1.",
      call. = FALSE
    )
  }
  if (family == "lognormal" && lower <= 0) {
    stop("A lognormal quantity must be positive.", call. = FALSE)
  }
  on_scale <- if (family == "lognormal") log else identity
  values <- on_scale(c(lower, middle, upper))
  probs <- if (is.null(middle)) levels[c(1, 3)] else levels
  z <- stats::qnorm(probs)
  # the two outer values alone give the distribution exactly
  sd <- (values[length(values)] - values[1]) / (z[length(z)] - z[1])
  mean <- values[1] - z[1] * sd
  if (!is.null(middle)) {
    # The three values cut the line into four bins, with the probabilities
    # the levels give. The distribution is the one giving the bins
    # probabilities closest to those, in the likelihood's sense.
    stated <- diff(c(0, probs, 1))
    misfit <- function(par) {
      binned <- diff(c(0, stats::pnorm(values, par[1], exp(par[2])), 1))
      -sum(stated * log(pmax(binned, .Machine$double.xmin)))
    }
    # start from the least-squares line through the values
    line <- stats::lm.fit(cbind(1, z), values)$coefficients
    best <- stats::optim(
      c(line[[1]], log(line[[2]])),
      misfit,
      control = list(reltol = 1e-14, maxit = 5000)
    )$par
    mean <- best[1]
    sd <- exp(best[2])
    fitted <- mean + sd * z
    if (max(abs(fitted - values)) > 0.02 * (values[3] - values[1])) {
      back <- if (family == "lognormal") exp else identity
      message(
        "No ", family, " distribution has these three percentiles. The ",
        "closest has ",
        paste(format(back(fitted), digits = 3), collapse = ", "),
        ". Consider another `family`."
      )
    }
  }
  prior <- if (family == "lognormal") {
    prior_lognormal(mean, sd)
  } else {
    prior_normal(mean, sd)
  }
  # kept for printing beside the percentiles the distribution has
  prior$stated <- stats::setNames(c(lower, middle, upper), probs)
  prior
}
