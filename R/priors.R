# Priors for the Bayesian fits: distributions, elicitation, hydraulic
# controls, and their assembly into the priors of a curve.

#' Priors for Bayesian rating curves
#'
#' The Bayesian fitting functions, [rc_powerlaw_bayes()] and
#' [rc_powerlaw2_bayes()], take a prior for each parameter of the
#' curve. `priors_1seg()` and `priors_2seg()` assemble them from what is
#' known of each segment's hydraulic control; see [controls]. A prior can
#' also be given for a parameter directly, in a list named as [coef()]
#' names the parameters: `a`, `b` and `c` for one segment, and `a1`, `b1`,
#' `c1`, `a2`, `b2` and `k` for two.
#'
#' A prior is one of:
#'
#' * a distribution: `prior_normal()`, `prior_lognormal()` or
#'   `prior_uniform()`, or what [elicit()] returns;
#' * a single number, to hold the parameter fixed at it;
#' * `prior_flat()`, for no information: every value is as likely as any
#'   other, or with `positive = TRUE`, every positive value;
#'
#' @section Defaults:
#' The defaults are the defaults of [control_powerlaw()]'s arguments,
#' and are deliberately vague. A parameter left out of a list gets the
#' same. The fit names the parameters left at their defaults, in a
#' message.
#'
#' * coefficients (`a`): `prior_flat(positive = TRUE)`;
#' * exponents (`b`): `prior_uniform(0, 4)`;
#' * the offset of the lower segment (`c`, `c1`) and the breakpoint
#'   (`k`): `prior_flat()`.
#'
#' @section A flat prior on the breakpoint:
#' A flat prior says every stage is as likely as the next, without limit.
#' Where the gaugings locate the breakpoint, that is enough. Where they do
#' not, there is nothing to hold it: above the highest gauging, or below
#' the lowest, the gaugings say nothing of the breakpoint, so every stage
#' out to infinity stays as probable as the next, and the sampler wanders
#' off. No other way of writing the curve avoids this. The fit warns if
#' the breakpoint leaves the gauged stages under a flat prior. A prior
#' with limits, such as `prior_uniform(0.5, 3)` from the height of the
#' banks, lets the breakpoint lie beyond the gaugings: there the fit
#' returns that prior, as it should.
#'
#' @param control,lower,upper A hydraulic control for the segment, from
#'   one of the [controls] functions. The default knows nothing.
#' @param positive Whether the flat prior covers the positive numbers
#'   only.
#' @param mean,sd The mean and standard deviation of a normal prior.
#' @param meanlog,sdlog The mean and standard deviation of the logarithm,
#'   for a lognormal prior; its median is `exp(meanlog)`.
#' @param min,max The limits of a uniform prior.
#' @param x A set of priors, or a prior.
#' @param ... Ignored.
#' @return `priors_1seg()` and `priors_2seg()` return a list of priors with
#'   class `"rc_priors"`, whose entries can be replaced.
#'   `prior_normal()`, `prior_lognormal()` and `prior_uniform()` return
#'   an object of class `"rc_prior"`, a list of the `family` and its
#'   parameters, `pars`. `prior_flat()` returns an object of class
#'   `"rc_prior_flat"`.
#' @seealso [controls], [elicit()]
#' @examples
#' priors_1seg(control_channel_rect(
#'   activation = elicit(-1.5, -0.5, family = "normal"),
#'   width = elicit(60, 90, family = "normal"),
#'   slope = elicit(0.0005, 0.002, family = "normal"),
#'   roughness = elicit(20, 40, family = "normal")
#' ))
#'
#' # a prior given for a parameter directly
#' p <- priors_2seg()
#' p$b2 <- prior_normal(1.67, 0.025)
#' p
#' @name priors
NULL


#' @rdname priors
#' @export
priors_1seg <- function(control = control_powerlaw()) {
  checkmate::assert_class(control, "rc_control")
  new_priors(list(
    a = control$coefficient,
    b = control$exponent,
    c = control$activation
  ))
}


#' @rdname priors
#' @export
priors_2seg <- function(
  lower = control_powerlaw(),
  upper = control_powerlaw()
) {
  checkmate::assert_class(lower, "rc_control")
  checkmate::assert_class(upper, "rc_control")
  new_priors(list(
    a1 = lower$coefficient,
    b1 = lower$exponent,
    c1 = lower$activation,
    a2 = upper$coefficient,
    b2 = upper$exponent,
    k = upper$activation
  ))
}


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
  cat(sprintf("  %-3s %s\n", names(labels), labels), sep = "")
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


#' Complete a set of priors
#'
#' Checks the priors given against the parameters of the curve, and fills
#' in defaults, with a message naming them.
#'
#' @param priors A `"rc_priors"` object or a named list.
#' @param names The curve's parameters.
#' @return A named list with a prior for each of `names`.
#' @noRd
complete_priors <- function(priors, names) {
  if (!inherits(priors, "rc_priors") && !checkmate::test_list(priors)) {
    stop(
      "`priors` must be made by `priors_1seg()` or `priors_2seg()`, or be ",
      "a named list of priors.",
      call. = FALSE
    )
  }
  priors <- unclass(priors)
  unknown <- setdiff(names(priors), names)
  if (length(unknown) || (length(priors) && is.null(names(priors)))) {
    stop(
      "`priors` must be named, by the parameters of this curve: ",
      paste0("`", names, "`", collapse = ", "),
      ".",
      if (length(unknown)) {
        paste0(" Not ", paste0("`", unknown, "`", collapse = ", "), ".")
      },
      call. = FALSE
    )
  }
  # the defaults are those of control_powerlaw()'s arguments
  blank <- control_powerlaw()
  default_for <- function(name) {
    switch(
      substr(name, 1, 1),
      a = blank$coefficient,
      b = blank$exponent,
      blank$activation
    )
  }
  out <- stats::setNames(vector("list", length(names)), names)
  for (name in names) {
    out[[name]] <- if (name %in% names(priors)) {
      check_prior(priors[[name]], name)
    } else {
      default_for(name)
    }
  }
  defaulted <- names[vapply(
    names,
    function(name) identical(out[[name]], default_for(name)),
    logical(1)
  )]
  if (length(defaulted)) {
    message(
      "Default priors used:\n",
      paste0(
        sprintf(
          "  %-3s %s\n",
          defaulted,
          vapply(out[defaulted], prior_label, character(1))
        ),
        collapse = ""
      ),
      "Give your own where you can; see ?priors."
    )
  }
  out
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
#' is the one whose three percentiles are closest to the values given, by
#' least squares (on the log scale for `"lognormal"`), and a message gives
#' its percentiles if they are noticeably off. A `middle` far from halfway between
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
#' @return A prior, as from [prior_normal()] or [prior_lognormal()].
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
    # a normal distribution's levels are a straight line in z, so the
    # closest to three of them is the least-squares line
    line <- stats::lm.fit(cbind(1, z), values)
    mean <- line$coefficients[[1]]
    sd <- line$coefficients[[2]]
    if (max(abs(line$residuals)) > 0.02 * (values[3] - values[1])) {
      back <- if (family == "lognormal") exp else identity
      message(
        "No ", family, " distribution has these three levels. The ",
        "closest has ",
        paste(format(back(line$fitted.values), digits = 3), collapse = ", "),
        ". Consider another `family`."
      )
    }
  }
  if (family == "lognormal") {
    prior_lognormal(mean, sd)
  } else {
    prior_normal(mean, sd)
  }
}
