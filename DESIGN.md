# Design notes

Decisions about how CSHShydRometry is built, why, and what they leave open.
They are here so that a contributor can extend the package without
rediscovering the reasoning, and can tell a deliberate choice from an
accident. When a decision changes, update its entry rather than adding a new
one, and say in NEWS.md what changed for users.

## Variance schemes

**Decision.** How the scatter of the gaugings is modelled is chosen by a
single `variance` argument taking a variance scheme: `var_const()`,
`var_prop()`, `var_power()` or `var_spec()`. The schemes describe
*variances*; the fits weight each gauging by the reciprocal of its variance,
and users never handle weights. The interface is marked experimental.

- `var_const()` is the same variance at every flow: ordinary least squares.
  It was earlier `var_none()`, which read as "no variance".
- `var_prop()` is a standard deviation proportional to the fitted flow. It is a *known*
  variance function: nothing about the scatter is estimated beyond its
  scale. Every fitting function supports it, by reweighting in rounds (fit,
  recompute the weights from the fitted values, refit), in
  `reweight_in_rounds()`.
- `var_power()` is a standard deviation proportional to a power of the
  fitted flow, with
  the power *estimated*. Estimating a variance parameter needs a likelihood,
  which `nlme::gnls()` provides, so it is available in `rc_powerlaw()` only.
- Both are built on an internal `var_nlme()`, which records the variance
  function in nlme's terms: `varPower(fixed = 1)` and `varPower()`. This is
  an internal convenience while `gnls()` does the estimating, not a
  commitment to nlme: see below.

**Why.**

- Variance, not weight, is the quantity people think in: how much a gauging
  scatters. Weights were an artefact of least squares, and would not carry
  over to other ways of fitting.
- Variances add, and weights do not. Describing variances leaves room to
  combine sources of scatter later, with `+`, for example measurement error
  and the rest. An earlier interface, `wts`, took weights; it was renamed
  before the first release for this reason.
- One argument, rather than a code plus settings that apply only to some
  codes, keeps the argument list short and avoids arguments whose meaning
  depends on another argument.
- A fixed variance function and an estimated one are different models, so
  they are different functions. An exponent argument that is sometimes fixed
  and sometimes estimated was tried and dropped.
- `var_prop()` is fitted by our own rounds, not by `nlme::gnls()`, for two
  reasons. It has to work in every fitting function, and most are not fitted
  with nlme (`loess()`, `lm()`, and `nls()` with bounds on the parameters).
  And on small datasets `gnls()` was unreliable: on 14 gaugings it stopped in
  different places from different starts, and failed outright with a tight
  tolerance, where the rounds reached the same estimate every time. The nlme
  object *describes* the model; it does not fit it.

**What it leaves open.**

- Further estimated shapes for the scatter, such as an exponential
  (`var_exp()`), would sit beside `var_power()`. A public interface to
  nlme's variance functions is deliberately not planned, since the package
  may move away from nlme.
- `gnls()` is an implementation choice, not a statistical necessity. The
  power could be estimated for any fitting function, for example by
  maximising the profile likelihood over the power, refitting at each value
  with the rounds. That would also extend `var_power()` beyond `rc_powerlaw()`, and
  could replace `gnls()` altogether.
- Sums of two estimated schemes, such as `var_const() + var_prop()`.
  That is a different model from `var_linear()`, which adds standard
  deviations, not variances.

## Scatter estimated beside known variances

**Decision.**

- `var_spec()` adds to `var_const()`, `var_prop()` or `var_linear()` with
  `+`. In a sum the variances given are absolute: each gauging's variance
  is its own plus that of the estimated scatter. `var_spec()` alone keeps
  its meaning, relative variances with a scale estimated.
- `var_linear()` is a standard deviation `g1 + g2 * flow`, with both
  estimated: BaRatin's remnant error. Every estimated scatter is written
  this way, in `fit$variance$scatter_sd`: constant scatter has `g2 = 0`
  and proportional scatter `g1 = 0`.
- The least-squares fits fit these by pseudo-likelihood, in
  `fit_with_scatter()`: fit the curve with the current variances by the
  fitting function's own weighted fit, estimate the scatter from the
  residuals by maximum likelihood, and repeat. One function serves every
  fitting function, by calling it back with `var_spec()`.
- The squared residuals are scaled by `n / (n - p)` when the scatter is
  estimated.
- The fit's `rse` is 1. The model underneath still estimates a scale; it
  is kept as `model_scale`, and divided out of the model's standard errors.
- Prediction limits are for a gauging with no measurement error.

**Why.**

- Known measurement uncertainty should always be usable, and taken at its
  word. `var_spec()` alone uses only its shape, and can say nothing of a
  new gauging.
- Two components cannot both have a free scale, so in a sum the known one
  is absolute.
- Pseudo-likelihood reuses the fits there are, with their bounds and their
  search over starting breakpoints. Full maximum likelihood would replace
  the fitting engine of every function. A nested search, refitting the
  curve for each trial value of the scatter, was considered: it costs
  several times as many fits for the same estimate.
- Without the `n / (n - p)` scaling, the scatter is the maximum-likelihood
  estimate, which is too small with few gaugings: by 8% with 38 gaugings
  and 6 parameters. With it, constant scatter and nothing known gives
  exactly the residual standard error of ordinary least squares, and
  proportional scatter that of `var_prop()`. The tests check both.
- The measurement error of a gauging yet to be made is not known. BaRatin
  makes the same choice for its total uncertainty.

**What it leaves open.**

- The limits treat the estimated scatter as known.
- For a two-segment curve, rounds after the first start from the
  breakpoint the first found, and fall back on the full search only if
  that fails. The bootstrap is still several times slower than with known
  weights.
- The same machinery could estimate the power in `var_power()` for every
  fitting function, and retire `nlme::gnls()`.
- A measurement uncertainty for the new gauging, to widen the prediction
  limits by, could be an argument of `predict()`.

## Bayesian fits

**Decision.**

- `rc_powerlaw_bayes()` and `rc_powerlaw2_bayes()` are named for the
  model with a `_bayes` suffix, not for BaRatin or BaM: the engine is an
  implementation choice. A second engine would be an `engine` argument.
- BaM does the sampling and nothing else. The fit keeps the posterior
  draws, in this package's notation, and `predict()` and every other
  method are computed from them in R. The curve is evaluated by
  `bayes_curve()`, which a test checks against BaM's own.
- BaM runs in a fresh temporary folder, deleted afterwards, and the fit
  fails unless BaM leaves its results there.
- `curve_parameters` is the draw with the highest posterior density.
- Prediction limits are exact percentiles of the mixture of normal
  distributions the draws give, found by bisection, not simulated.
- The sampler has one setting, `n_draws`. RBaM writes BaM's
  configuration files and this package runs the program, since RBaM's
  own runner cannot pass it a seed.
- Parameters with a flat or uniform prior start the sampler from the
  least-squares fit of the same curve.

**Why.**

- Computing from the draws means a saved fit works without BaM, BaM runs
  once per fit, and BaM's own prediction machinery is not needed.
- BaM reports a failure on the console and exits as if it had succeeded,
  and RBaM passes it a `~` it cannot read. A stale folder would give the
  previous fit's results back without complaint.
- Simulated prediction limits from 500 draws flicker from stage to stage.
- From the middle of wide uniform priors, the sampler settled on a
  degenerate two-segment curve at Sauze, with the breakpoint at its upper
  bound. Started from the least-squares fit, the same priors give a fit
  that agrees with least squares. Starting values do not change the
  posterior.
- BaRatin's notation is not used: it writes `Q = a (h - b)^c`, swapping
  this package's `b` and `c`, and gives every control an activation stage
  `k`. Here the lower control's activation stage is `c1`, and the upper
  one's is the breakpoint, `k`.

**What it leaves open.**

- Nothing checks that the sampler converged. That is the business of
  packages for the purpose, such as posterior and coda, which take
  `fit$draws`; the draws are one thinned chain, so diagnostics that
  compare chains need several fits.
- The burn-in, the thinning and the adaptation of the sampler are fixed
  at BaM's defaults. `n_draws` only lengthens the run.
- `combine = "add"` cannot be fitted: no control matrix describes it.
- More than two segments, which BaM's control matrix already allows.
- Under `"replace"`, priors are for `a2`, and `c2` is derived; the
  least-squares fit estimates `c2` and derives `a2`. A prior on `c2` is
  not possible.
- `var_prop()` is fitted as BaM's linear remnant error with its constant
  confined to a sliver above zero, since BaM will not fix it.

## Priors

**Decision.**

- A prior is a distribution from `prior_normal()`, `prior_lognormal()`
  or `prior_uniform()`, a number for a fixed value, or `prior_flat()`.
  `NULL` is not a prior: it means absent, not unknown. A distribution is a list of its family and
  parameters, of class `rc_prior`.
- Priors are assembled from a hydraulic control for each segment, by
  `priors_1seg()` and `priors_2seg()`, into a plain list named as `coef()`
  names the parameters, which can also be written by hand.
- One `priors_2seg()` serves both ways of combining segments: the
  parameters with priors are the same.
- `control_*()` functions follow BaRatin's formulas and default values,
  one shape each. Shapes are not mixed.
- The coefficient's prior is lognormal, by first-order propagation of the
  quantities' relative uncertainties. BaRatin's is normal.
- `elicit()` takes percentiles. With three, it fits by least squares on
  the percentiles.
- The defaults are the defaults of `control_powerlaw()`'s arguments, in
  plain sight: flat for the activation stage (offset and breakpoint),
  flat and positive for the coefficient, uniform from 0 to 4 for the
  exponent. A quantity of a control that is not known is flat too. The
  fit names the parameters left at their defaults in a message.
- No default looks at the gaugings.
- A bare number holds a parameter fixed; no wrapper is asked for.
- `elicit()` has no default family, and it must be named.

**Why.**

- Three constructors offer exactly what the engine takes. Distribution
  objects from a package (distionary, distributional) were used at first:
  they offer dozens of families, and BaM, which evaluates the prior's
  density in its own Fortran, takes a fixed few, with no gamma or beta.
  Of those few, the others (GEV, GPD, Gumbel, Pearson III, exponential,
  triangular) are not ones a rating curve's parameter would be given.
  A package would be a dependency for every user, to refuse most of what
  it offers. An engine that takes any density would change this.
- A lognormal coefficient stays positive however uncertain its
  ingredients; a normal one for a roughness of 20 +/- 10 does not. One
  rule, relative variances adding, covers every control.
- Each shape has its own formula for the coefficient, with different
  ingredients, and BaM's priors are independent, so the coefficient cannot
  follow a mixture of shapes.
- For three percentiles, least squares on *probabilities* was tried: the
  tails can be off by at most their own probability, so the fit matched
  the middle and ignored an outer value entirely.
- With the default priors, a Bayesian fit is the counterpart of the
  least-squares fit, and each piece of hydraulic knowledge tightens it.
- A message, not a warning: a warning on every default fit teaches people
  to ignore warnings.

**What it leaves open.**

- A flat prior on the breakpoint gives an improper posterior: beyond the
  gaugings the likelihood does not depend on the breakpoint. No
  reparameterization changes that. Where the gaugings locate the
  breakpoint the sampler stays there in practice (Sauze, 38 gaugings);
  on 12 of them it went to hundreds of metres. The fit warns when the
  breakpoint leaves the gauged stages under a flat prior. An earlier
  default, uniform over the gauged stages, was dropped so that no prior
  uses the data. Requiring a prior with limits for the breakpoint is the
  stricter alternative.
- Gravity is fixed at 9.81, and the quantities are taken as independent.
- BaRatin's other controls (trapezoidal and circular sections, compound
  weirs) are not power laws in the depth, and need BaM's free-form model.
- Weights on several shapes, to widen the exponent's prior.
- Drawing the prior curve, which BaRatin recommends checking.

## Naming

**Decision.**

- `rc_*()` functions fit models, and only they use the prefix. Internal
  helpers do not.
- Fitting functions are named for the model, not the fitting algorithm:
  `rc_powerlaw()`, not `rc_nls()`. A `_log` suffix marks a fit on the log-log
  scale.
- Names are `rc_<shape>_<loss>()`, with least squares unmarked:
  `rc_powerlaw()`, `rc_powerlaw_bayes()`.
- The number of segments is part of the shape, as purrr counts inputs in
  `map()` and `map2()`: `rc_powerlaw()`, `rc_powerlaw2()`,
  `rc_powerlaw2_bayes()`.
- A curve of any number of segments is to be `rc_powerlawp()`, after
  `pmap()`, with the number as an argument, `segments`. `rc_powerlaw()`
  and `rc_powerlaw2()` stay as its convenient special cases.
- Earlier names were `rc_2seg_powerlaw()`, then `rc_powerlaw_2seg()`.
  With the shape first, every power law sorts together, and the short
  form keeps the Bayesian names bearable.
- A single `rc_powerlaw(segments = )` was considered: the arguments of
  the breakpoint would sit unused on every one-segment fit.
- Arguments and columns are named in full (`discharge`, `stage`), not with
  extreme abbreviations (`q`, `h`).
- In formulas, a power law is `Q = a (h - c)^b`, and the parameters are
  named `a`, `b` and `c` in `curve_parameters` and `coef()`. As an argument, though, `c`
  is named `offset`.

**Why.**

- `c` lines up with `a` and `b`. The alternative, `h_0`, reads as the stage
  of zero flow, which `c` is only for a single power law: for a segment of a
  multi-segment curve it is not.
- An argument `c = ` reads as R's `c()`, so the argument has a name in
  words. "Offset" holds for any segment; "zero flow stage" does not.

## Arguments

**Decision.**

- In exported functions, `...` sits straight after the required arguments,
  so every optional argument must be named in full. Fitting functions reject
  anything passed through `...` with `rlang::check_dots_empty()`.
- `discharge` and `stage` are evaluated in `data`, so they can refer to its
  columns.
- In `predict()`, the stages to predict at are `new_stage`, distinct from the
  `stage` the curve was fitted to.
- `predict()` methods check that `...` is empty too, rather than passing it
  on, except with `method = "boot"`, where `...` goes to the bootstrap, for
  `B`, and the bootstrap checks it.
- No function takes a seed for R's random numbers: call `set.seed()`
  first. A seed argument that calls `set.seed()` resets the user's stream
  as a side effect. BaM is a separate program with its own generator,
  so each Bayesian fit draws BaM's seed from R's stream, and `set.seed()`
  governs those fits too. A test checks it.
- Every fit has `method = "boot"`, from one function, `boot_limits()`: it
  refits with the function named by the fit's class and the arguments in
  `settings`. The scatter of a new gauging comes from the fit's variance
  scheme and residual standard error, as for the delta method, so the two
  methods' prediction limits differ only in the curve's uncertainty.
- The variances given to `var_spec()` are *not*: they are an ordinary vector,
  evaluated where `var_spec()` is called. A variance scheme is an object in
  its own right, which can be made in one place and used in another, so an
  expression captured inside it would take its meaning from whichever fit's
  `data` it later met: a column could silently stand in for a variable of
  the same name, and a misspelt column would only fail inside the fit. The
  convenience (not writing `data$`) is small. Adding evaluation in `data`
  later would not break anyone's code, whereas removing it would, so it was
  left out until it is asked for.

## What a fit contains

**Decision.** Every fit has `gaugings`, `curve_parameters` and `settings`, and, where
it takes a `variance` argument, `variance`; see `?rating_curve`. Other
elements, such as `model`, `rse`, `weights_used` and `irls`, depend on how
the fit is computed, and are documented as liable to change. Users get
fitted values, residuals and parameters through `fitted()`, `residuals()`
and `coef()`.

- `curve_parameters` holds the parameters of the *curve* only, as a named list with one
  element per parameter type and, for multi-segment curves, one value per
  segment. Elements may differ in length, where a configuration fixes a
  parameter. `coef()` flattens it.
- Parameters of the *scatter*, such as the power estimated under
  `var_power()`, are not curve parameters: they live in the variance
  scheme, `fit$variance`.
- `model`, the underlying model object, is kept out of the interface
  because the engine is expected to change, for example to likelihood
  fitting when variance schemes are combined.
- `settings` records the arguments as given, so that a fit can be refitted
  (the bootstrap does this).

## Output of `predict()`

**Decision.** `predict()` returns a tibble with the same columns whatever the
model, method or variance scheme: `stage`, `fit`, and, when asked for,
`ci_lwr`/`ci_upr`, `pi_lwr`/`pi_upr` and `pred_sd`. A quantity that cannot
be computed is `NA`, not a missing column. `pred_sd` is the prediction
standard deviation, of a new gauging about the fitted curve, and not the
standard error of the curve. It is in the units of discharge: for a fit on
the log scale it is the standard deviation of the lognormal distribution
the fit implies for a new gauging.

**Why.** Results from different approaches then stack with `rbind()`. Tables
are always tibbles, and the package imports from tibble so that loading it
loads tibble: otherwise a tibble behaves like a data frame (printing, `[`,
partial matching with `$`) until something else loads tibble, and the same
script can behave differently from one session to the next.

## Fits on the log-log scale

**Decision.** `rc_powerlaw_log()` takes no `variance`, and holds the offset fixed
when `offset` is given.

**Why.** Equal scatter on the log scale already means scatter proportional to
the flow, which is usually the reason to model the variance. Taking logs
does not always even out the scatter, though, so a variance scheme on the
log scale is a possible
extension. A known `offset` makes the model linear in its other
parameters, fitted exactly by `lm()`. Fixing it at an *estimate* gives the
same curve with limits that leave out its uncertainty; that is how the former
`rc_log_ols()` behaved, and it is reproduced by fitting twice rather than
built in.

## Two-segment fits

**Decision.**

- `rc_powerlaw2()` tries several starting breakpoints and keeps the most
  likely fit, because the fit is sensitive to where it starts.
- `predict()` offers `method = "delta"` (the default, fast, unreliable near
  the breakpoint) and `method = "boot"`.
- The bootstrap repeats the full breakpoint search for every resample.
- Of the fits from different starts, the one kept has the smallest loss:
  the quantity the fit minimises. Under `var_prop()`, that is the Gamma
  quasi-likelihood (negated), not the sum of squared relative residuals:
  reweighting in rounds settles where the quasi-likelihood is maximised.
- How the segments combine above the breakpoint is `combine = "replace"`,
  `"add"` or `"growing"`.

**Why.**

- Starting each resample from the original breakpoint, or from the optima
  the original search found, was tried. It missed the resample's best fit in
  up to half of the resamples, which would understate the uncertainty in the
  breakpoint.
- A method drawing parameters from their asymptotic normal distribution
  (`"sim"`) was tried and removed: where a segment is poorly identified, the
  draws too often give impossible curves.
- `combine` was earlier `config`, after BaRatin's configuration matrix,
  which says which segments carry flow in which range of stage: a row per
  range, a column per segment. With two segments BaM accepts only two
  matrices, `rbind(c(1, 0), c(0, 1))` ("replace") and
  `rbind(c(1, 0), c(1, 1))` ("growing"), so they are named in words.
- `"add"` was long taken to be the second matrix, and is not: it holds the
  lower power law at its discharge at the breakpoint, where BaRatin's
  goes on rising with stage. No matrix describes `"add"`, and with
  `b2 > 1` its discharge stops rising for an instant at the breakpoint.
  `"growing"` was added beside it in December 2026; whether to keep
  `"add"` is to be discussed.

**What it leaves open.**

- With more segments, two words will not be enough. `combine` could also
  accept a configuration matrix, with `"replace"` and `"growing"` kept as
  shorthands, so no existing code breaks. A matrix is hard to write and
  read, though, so how users specify one needs more thought.
