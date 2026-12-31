# Hydraulic controls: priors for a segment's coefficient and exponent from
# what is known of the channel or structure that controls the flow.

#' Hydraulic controls, for the priors of a Bayesian fit
#'
#' Each segment of a rating curve is a power law, `Q = a (h - c)^b`,
#' because the flow is governed by a hydraulic control: a weir or other
#' section where the flow is critical, or a reach of channel whose
#' friction sets the flow. The kind of control gives the exponent `b`, and
#' its dimensions give the coefficient `a`. These functions turn what is
#' known of a control into priors for its segment, to be given to
#' [rc_powerlaw_bayes()] as `control`, or to [rc_powerlaw2_bayes()]
#' as `control_lower` and `control_upper`. The formulas, and the default
#' values of the exponents and discharge coefficients, are those of
#' BaRatin's documentation
#' (<https://baratin-tools.github.io/en/doc/topics/hydraulic-controls/>);
#' the method is that of Le Coz et al. (2014).
#'
#' **Units.** The formulas take gravity as 9.81 m/s^2, so a control's
#' dimensions must be in metres, and the gaugings it is fitted to must
#' have their stage in metres and their discharge in cubic metres per
#' second. Angles are in degrees. Elsewhere in the package the units are
#' your own.
#'
#' Describe each quantity by a distribution, most simply with [elicit()],
#' or by a single number if it is known exactly. A quantity left at its
#' default, `prior_flat(positive = TRUE)`, is not known: the coefficient
#' then cannot be worked out, and is not known either.
#'
#' | Control | Coefficient `a` | Exponent `b` |
#' |---|---|---|
#' | `control_weir_rect()` | `discharge_coef * sqrt(2 g) * width` | 1.5 |
#' | `control_weir_parabolic()` | `discharge_coef * sqrt(2 g) * width / sqrt(height)` | 2 |
#' | `control_weir_vnotch()` | `discharge_coef * sqrt(2 g) * tan(angle / 2)` | 2.5 |
#' | `control_orifice()` | `discharge_coef * sqrt(2 g) * area` | 0.5 |
#' | `control_channel_rect()` | `strickler * sqrt(slope) * width` | 5/3 |
#' | `control_channel_parabolic()` | `strickler * sqrt(slope) * (2/3)^(5/3) * width / sqrt(height)` | 13/6 |
#' | `control_channel_triangular()` | `strickler * sqrt(slope) * tan(angle / 2) * (sin(angle / 2) / 2)^(2/3)` | 8/3 |
#'
#' With Manning's n in place of the Strickler coefficient, `strickler` is
#' `1 / manning`.
#'
#' `control_generic()` is for a control of no particular kind: one that
#' is none of these, or about which nothing is known. It takes priors
#' for the coefficient and exponent themselves, and its defaults say as
#' little as can be said.
#'
#' No natural channel is a rectangle. `control_channel_rect()` stands for a
#' channel much wider than it is deep, whose bed can be taken as level
#' across a representative reach; the uncertainty on its exponent allows
#' for the difference. Use the parabolic or triangular channel where the
#' section narrows markedly towards the bed.
#'
#' @section How the coefficient's prior is made:
#' The coefficient is a product of powers of the quantities given, so its
#' prior is lognormal: its median is the formula at their means, and its
#' relative uncertainty combines theirs, each in proportion to how
#' strongly the coefficient depends on it (first-order propagation, with
#' the quantities taken as independent). BaRatin gives the coefficient a
#' normal prior by the same propagation; a lognormal one stays positive
#' however uncertain the quantities are. Gravity is taken as 9.81 m/s^2,
#' without uncertainty.
#'
#' @param activation The stage at which the control starts to govern the
#'   flow. For the lowest control it is the stage of zero flow, `c`: the
#'   crest of a weir, or the mean level of the bed. For an upper control
#'   it is the breakpoint, `k`.
#' @param width The width of the weir's crest or of the channel, in
#'   metres. For a parabolic section, its width at `height`.
#' @param height For a parabolic section, the height above its lowest
#'   point at which `width` is measured, in metres.
#' @param angle The opening angle of a V-notch or triangular channel, in
#'   degrees. An angle below 10 gives a warning, in case it is in radians.
#' @param area The area of the orifice, in square metres.
#' @param slope The slope of the channel's bed or of the water surface at
#'   low flow, as a fraction: 0.001 for 1 m per km.
#' @param strickler,manning The roughness of the channel: its Strickler
#'   coefficient, in m^(1/3)/s, or Manning's n, which is its reciprocal.
#'   Give one of them, by name. Natural channels usually have a Strickler
#'   coefficient between about 10 and 50, which is a Manning's n between
#'   0.02 and 0.1; see tables such as Chow's (1959). A value that could
#'   only be the other kind is refused.
#' @param discharge_coef The discharge coefficient of the weir or orifice,
#'   as BaRatin defines it: the number that multiplies `sqrt(2 g)` and the
#'   dimensions in the table above. For a weir that is not the coefficient
#'   `Cd` of most textbooks, whose formulas carry a further constant: it
#'   is `(2/3) Cd` for a rectangular weir and `(8/15) Cd` for a V-notch,
#'   and the parabolic weir's holds its formula's constant in the same
#'   way. A textbook `Cd` of 0.6 for a rectangular weir is 0.4 here. For
#'   an orifice the two are the same. The defaults are BaRatin's.
#' @param coefficient,exponent For `control_generic()`, priors for `a`
#'   and `b` themselves.
#' @param x A control.
#' @param ... Not used. In the channel controls, it makes `strickler` and
#'   `manning` be given by name.
#' @return An object of class `"rc_control"`: a list of the priors for the
#'   segment's `activation`, `coefficient` and `exponent`.
#' @references Le Coz, J., Renard, B., Bonnifait, L., Branger, F. and
#'   Le Boursicaud, R. (2014). Combining hydraulic knowledge and uncertain
#'   gaugings in the estimation of hydrometric rating curves: A Bayesian
#'   approach. *Journal of Hydrology*, 509, 573-587.
#'   \doi{10.1016/j.jhydrol.2013.11.016}
#'
#'   Chow, V. T. (1959). *Open-channel hydraulics*. McGraw-Hill.
#' @seealso [priors], [elicit()]
#' @examples
#' # a natural riffle acting as a weir about 8 m wide, with its crest
#' # somewhere between 0.2 m below and 0.2 m above the gauge's zero
#' control_weir_rect(
#'   activation = elicit(-0.2, 0.2, family = "normal"),
#'   width = elicit(6, 10, family = "normal")
#' )
#'
#' # a channel of unknown slope: the coefficient's prior is flat
#' control_channel_rect(
#'   width = elicit(25, 40, family = "normal"),
#'   strickler = elicit(20, 40, family = "normal")
#' )
#'
#' # the same roughness, as Manning's n
#' control_channel_rect(
#'   width = elicit(25, 40, family = "normal"),
#'   manning = elicit(0.025, 0.05, family = "normal")
#' )
#' @name controls
NULL


# Strickler's and the weir formulas are in SI units.
sqrt_2g <- sqrt(2 * 9.81)


#' @rdname controls
#' @export
control_generic <- function(
  activation = prior_flat(),
  coefficient = prior_flat(positive = TRUE),
  exponent = prior_uniform(0, 4)
) {
  structure(
    list(
      activation = check_prior(activation, "activation"),
      coefficient = check_prior(coefficient, "coefficient"),
      exponent = check_prior(exponent, "exponent")
    ),
    class = "rc_control"
  )
}


#' @rdname controls
#' @export
control_weir_rect <- function(
  activation = prior_flat(),
  width = prior_flat(positive = TRUE),
  discharge_coef = prior_normal(0.4, 0.05)
) {
  control_from(
    activation,
    exponent = 1.5,
    constant = sqrt_2g,
    list(discharge_coef = discharge_coef, width = width),
    powers = c(1, 1)
  )
}


#' @rdname controls
#' @export
control_weir_parabolic <- function(
  activation = prior_flat(),
  width = prior_flat(positive = TRUE),
  height = prior_flat(positive = TRUE),
  discharge_coef = prior_normal(0.22, 0.02)
) {
  control_from(
    activation,
    exponent = 2,
    constant = sqrt_2g,
    list(discharge_coef = discharge_coef, width = width, height = height),
    powers = c(1, 1, -0.5)
  )
}


#' @rdname controls
#' @export
control_weir_vnotch <- function(
  activation = prior_flat(),
  angle = prior_flat(positive = TRUE),
  discharge_coef = prior_normal(0.31, 0.025)
) {
  control_from(
    activation,
    exponent = 2.5,
    constant = sqrt_2g,
    list(discharge_coef = discharge_coef, angle = angle),
    powers = c(1, NA),
    of_angle = function(half) tan(half)
  )
}


#' @rdname controls
#' @export
control_orifice <- function(
  activation = prior_flat(),
  area = prior_flat(positive = TRUE),
  discharge_coef = prior_normal(0.6, 0.05)
) {
  control_from(
    activation,
    exponent = 0.5,
    constant = sqrt_2g,
    list(discharge_coef = discharge_coef, area = area),
    powers = c(1, 1)
  )
}


#' @rdname controls
#' @export
control_channel_rect <- function(
  activation = prior_flat(),
  width = prior_flat(positive = TRUE),
  slope = prior_flat(positive = TRUE),
  ...,
  strickler = prior_flat(positive = TRUE),
  manning
) {
  rlang::check_dots_empty()
  rlang::check_exclusive(strickler, manning, .require = FALSE)
  rough <- roughness(strickler, manning)
  control_from(
    activation,
    exponent = 5 / 3,
    constant = 1,
    c(rough$quantity, list(slope = slope, width = width)),
    powers = c(rough$power, 0.5, 1)
  )
}


#' @rdname controls
#' @export
control_channel_parabolic <- function(
  activation = prior_flat(),
  width = prior_flat(positive = TRUE),
  height = prior_flat(positive = TRUE),
  slope = prior_flat(positive = TRUE),
  ...,
  strickler = prior_flat(positive = TRUE),
  manning
) {
  rlang::check_dots_empty()
  rlang::check_exclusive(strickler, manning, .require = FALSE)
  rough <- roughness(strickler, manning)
  control_from(
    activation,
    exponent = 13 / 6,
    constant = (2 / 3)^(5 / 3),
    c(rough$quantity, list(slope = slope, width = width, height = height)),
    powers = c(rough$power, 0.5, 1, -0.5)
  )
}


#' @rdname controls
#' @export
control_channel_triangular <- function(
  activation = prior_flat(),
  angle = prior_flat(positive = TRUE),
  slope = prior_flat(positive = TRUE),
  ...,
  strickler = prior_flat(positive = TRUE),
  manning
) {
  rlang::check_dots_empty()
  rlang::check_exclusive(strickler, manning, .require = FALSE)
  rough <- roughness(strickler, manning)
  control_from(
    activation,
    exponent = 8 / 3,
    constant = 1,
    c(rough$quantity, list(slope = slope, angle = angle)),
    powers = c(rough$power, 0.5, NA),
    of_angle = function(half) tan(half) * (sin(half) / 2)^(2 / 3)
  )
}


#' @rdname controls
#' @export
print.rc_control <- function(x, ...) {
  cat("Hydraulic control, with priors:\n")
  labels <- vapply(unclass(x), prior_label, character(1))
  cat(sprintf("  %-11s %s\n", names(labels), labels), sep = "")
  invisible(x)
}


#' A channel's roughness, as it enters the coefficient
#'
#' Strickler's coefficient multiplies the coefficient; Manning's n, its
#' reciprocal, divides it. A value far on the wrong side of 1 is the other
#' kind given by mistake, and is refused: a Strickler coefficient is in
#' the tens, a Manning's n in the hundredths.
#'
#' @param strickler,manning As given to a channel control; one is missing.
#' @return A list: the `quantity`, a named list of one, and its `power`.
#' @noRd
roughness <- function(strickler, manning) {
  typical <- function(q) {
    if (is.numeric(q)) {
      q
    } else if (inherits(q, "rc_prior")) {
      prior_moments(q)[["mean"]]
    }
  }
  if (missing(manning)) {
    if (isTRUE(typical(strickler) < 1)) {
      stop(
        "A Strickler coefficient of ", signif(typical(strickler), 3),
        " is not plausible: natural channels have about 10 to 50. If it ",
        "is Manning's n, give it as `manning = `.",
        call. = FALSE
      )
    }
    return(list(quantity = list(strickler = strickler), power = 1))
  }
  if (isTRUE(typical(manning) > 1)) {
    stop(
      "A Manning's n of ", signif(typical(manning), 3), " is not ",
      "plausible: natural channels have about 0.02 to 0.1. If it is a ",
      "Strickler coefficient, give it as `strickler = `.",
      call. = FALSE
    )
  }
  list(quantity = list(manning = manning), power = -1)
}


#' A control from its hydraulic formula
#'
#' The coefficient is `constant` times the product of the `quantities`,
#' each raised to its power, or for an angle, passed through `of_angle`.
#' Its prior is lognormal about the formula at the quantities' means, with
#' the variance of its log the sum of the squared relative uncertainties,
#' each times its power: first-order propagation. For an angle the power is
#' the formula's elasticity at the mean, found numerically.
#'
#' @param activation Prior for the activation stage.
#' @param exponent The control's exponent; its prior is normal about it,
#'   with standard deviation 0.025 (BaRatin's +/- 0.05).
#' @param constant Multiplier in the formula.
#' @param quantities Named list of distributions, numbers or flat priors.
#' @param powers The power of each quantity; `NA` for an angle in degrees.
#' @param of_angle Function of half the angle, in radians.
#' @return An `"rc_control"`.
#' @noRd
control_from <- function(
  activation,
  exponent,
  constant,
  quantities,
  powers,
  of_angle = NULL
) {
  for (name in names(quantities)) {
    q <- quantities[[name]]
    ok <- checkmate::test_number(q, finite = TRUE) ||
      inherits(q, c("rc_prior", "rc_prior_flat"))
    if (!ok) {
      stop(
        "`", name, "` must be a distribution (as from `elicit()`), a ",
        "single number, or `prior_flat(positive = TRUE)` if it is not ",
        "known.",
        call. = FALSE
      )
    }
    if (name == "angle" && !inherits(q, "rc_prior_flat")) {
      degrees <- if (is.numeric(q)) q else prior_moments(q)[["mean"]]
      if (degrees >= 180) {
        stop("`angle` must be below 180 degrees.", call. = FALSE)
      }
      # an angle in radians is below a full turn, 6.28
      if (degrees < 10) {
        warning(
          "`angle` is in degrees, and ", signif(degrees, 3), " degrees is ",
          "a very narrow opening. If it is in radians, multiply it by ",
          "180 / pi.",
          call. = FALSE
        )
      }
    }
  }
  coefficient <- prior_flat(positive = TRUE)
  if (!any(vapply(quantities, inherits, logical(1), "rc_prior_flat"))) {
    means <- vapply(
      quantities,
      function(q) if (is.numeric(q)) q else prior_moments(q)[["mean"]],
      numeric(1)
    )
    sds <- vapply(
      quantities,
      function(q) if (is.numeric(q)) 0 else prior_moments(q)[["sd"]],
      numeric(1)
    )
    if (any(means <= 0)) {
      stop(
        "The quantities describing a control must be positive on average.",
        call. = FALSE
      )
    }
    factors <- means^powers
    angle <- is.na(powers)
    if (any(angle)) {
      half <- function(degrees) of_angle(degrees * pi / 360)
      at <- means[angle]
      factors[angle] <- half(at)
      # elasticity: d log f / d log angle, by a central difference
      step <- at * 1e-4
      powers[angle] <- (log(half(at + step)) - log(half(at - step))) /
        (log(at + step) - log(at - step))
    }
    median <- constant * prod(factors)
    sdlog <- sqrt(sum((powers * sds / means)^2))
    coefficient <- if (sdlog == 0) {
      median
    } else {
      prior_lognormal(log(median), sdlog)
    }
  }
  control_generic(
    activation = activation,
    coefficient = coefficient,
    exponent = prior_normal(exponent, 0.025)
  )
}
