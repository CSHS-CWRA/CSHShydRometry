# Design notes

Decisions about how CSHShydRometry is built, why, and what they leave open.
They are here so that a contributor can extend the package without
rediscovering the reasoning, and can tell a deliberate choice from an
accident. When a decision changes, update its entry rather than adding a new
one.

## Where the code is

The files of `R/`, in an order to read them in. Each opens with a line
saying what it holds.

| File | Holds |
|---|---|
| `rating-curve.R` | What every fit contains, and the methods that rely on it: `print()`, `coef()`, `vcov()`, `fitted()`, `residuals()`. |
| `oneseg-powerlaw.R`, `oneseg-powerlaw-log.R`, `oneseg-poly.R`, `oneseg-loess.R`, `twoseg-fit.R` | One fitting function each. |
| `shared.R` | What the fitting functions share: checks on their arguments, the gaugings they keep, and steps several of them fit by. |
| `variance.R`, `scatter.R` | The variance schemes, and the fit in rounds that estimates scatter beside variances that are known. |
| `predict.R`, `method.R`, `boot.R` | `predict()` for the least-squares fits, the delta-method limits, the `method` argument, and the bootstrap. |
| `rating-table.R`, `plot.R` | `rating_table()` and the plots. |
| `bayes.R`, `priors.R`, `controls.R` | The Bayesian fits and their `predict()`, the priors, and the hydraulic controls that make priors. |
| `data.R`, `CSHShydRometry-package.R` | The datasets' help, and the package's. |

Comments that start `# --` mark the parts of the longer files, and the
steps inside a fitting function. The fitting functions share a layout:
the arguments; the gaugings with nothing missing, and the variance
scheme; the fits made by fitting more than once (scatter estimated
beside known variances, gaugings of no flow); the curve; the fit. The
first two parts are the same lines in each, since `discharge` and
`stage` have to be captured in the function they are arguments of.

## Variance schemes

**Decision.** How the scatter of the gaugings is modelled is chosen by a
single `variance` argument taking a variance scheme: `var_const()`,
`var_prop()`, `var_power()` or `var_linear()`. The schemes describe
*variances*; the fits weight each gauging by the reciprocal of its variance,
and users never handle weights. The interface is marked experimental. What
is known of each gauging's measurement uncertainty is not a scheme: it is
the `measurement_sd` argument; see "Measurement uncertainty".

- `var_prop()` is the default of every fit that takes `variance`,
  least-squares and Bayesian. It was `var_const()` until an outside review
  (2026-12) ran the bare call: on the Thompson the limits at the lowest
  stage were about ±100% of the discharge against ±9%, and on Sauze the
  two-segment fit put the offset on its bound. Gauging uncertainty is close
  to a percentage of the discharge, so the default should say so; constant
  variance lets the floods decide the curve.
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
- Constant plus proportional *variances*, both estimated. That is a
  different model from `var_linear()`, which adds standard deviations. It
  would be a scheme of its own, not a sum of two: schemes do not add (see
  "Measurement uncertainty").

## Measurement uncertainty

**Decision.**

- A gauging's variance has two parts: its measurement uncertainty, which
  is known, and the scatter of the true discharge about the curve, which
  is estimated. The first is the fit's `measurement_sd` argument, a
  standard deviation evaluated in `data`, 0 by default. The second is the
  variance scheme. The two variances add, and the uncertainty given is
  absolute, in the units of discharge.
- There is one estimated scatter, and nothing else to add to it.
- `var_power()` with `measurement_sd` is an error for now. `gnls()`, the
  engine behind `var_power()`, cannot add known variances to the ones it
  estimates. It is a limit of the engine and not of the model, and the
  help and the error say so. It goes when the power is estimated by the
  rounds of `fit_with_scatter()` (see "What it leaves open").
- A new gauging's own uncertainty is `new_measurement_sd`, 0 by default,
  in `predict()`, `residuals()`, `plot()` and `plot_time()`. Prediction
  limits and `pred_sd` include it. So there are three intervals at a
  stage: for the curve (confidence limits), for the true discharge
  (prediction limits, as they come), and for a gauging (prediction limits
  with `new_measurement_sd`).
- Bands drawn by `plot()` never include measurement uncertainty, and a
  note says so where the fit was given `measurement_sd`.
- With `measurement_sd` left at 0 the fit is the classical one, and the
  scheme describes all of the scatter.
- The help says what measurement error is and how it enters the
  variances, and stops there. It does not say what a `measurement_sd` of
  0 means for the limits: 0 is both "next to none" and "not told", the
  fit cannot tell them apart, and which it is is the user's to know
  (Vincenzo, 2026-12-30). For the same reason `new_measurement_sd` is
  taken on any fit, with no warning: gaugings fitted with next to no
  error, and a later one with some, is a fair use.
- `var_linear()` is a standard deviation `g1 + g2 * flow`, with both
  estimated: BaRatin's remnant error. Every estimated scatter is written
  this way, in `fit$variance$scatter_sd`: constant scatter has `g2 = 0`
  and proportional scatter `g1 = 0`.
- The least-squares fits fit these by pseudo-likelihood, in
  `fit_with_scatter()`: fit the curve with the current variances by the
  fitting function's own weighted fit, estimate the scatter from the
  residuals by maximum likelihood, and repeat. One function serves every
  fitting function, by calling it back with the variances held
  (`var_fixed()`, internal).
- Where some gaugings have a `measurement_sd` of 0 and the scatter is
  proportional, the rounds start from the proportional fit. An unweighted
  start can put the curve at no flow under a low gauging, whose variance
  is then nothing.
- The squared residuals are scaled by `n / (n - p)` when the scatter is
  estimated.
- The fit's `rse` is 1. The model underneath still estimates a scale; it
  is kept as `model_scale`, and divided out of the model's standard errors.
- `new_measurement_sd` is added after the fact, in `add_measurement()`,
  which every `predict()` method passes through (`predict_rows()`): the
  standard deviation behind the limits is read back from them and widened.
  For `rc_powerlaw_log()` it is taken to the log scale to first order, as
  a fraction of the fitted discharge. The Bayesian fits recompute their
  limits with each draw's scatter widened.

**Why.**

- Until 2026-12 the known variances were a scheme, `var_spec()`, added to
  another with `+`, and `var_spec()` alone meant relative variances with a
  scale estimated. A `+` suggests that any schemes add, and gives no way
  to say what each term is for. The literature has one structure only:
  known gauging uncertainty plus one estimated remnant term (BaRatin's
  `Yu` and remnant error; Le Coz et al. 2014; Kiang et al. 2018). No one
  adds a second estimated source by hand.
- An argument can be evaluated in `data`, which a scheme could not: a
  scheme is an object made in one place and used in another.
- `var_spec()` alone was dropped with the `+`. It used the uncertainties
  for their shape only and could say nothing of a new gauging, so it had
  no prediction limits. Taking them at their word with scatter beyond
  them is the better model, and is what `measurement_sd` gives.
- A standard deviation, not a variance: it is what gaugings are reported
  with.
- Switches for each source of uncertainty in the limits were considered.
  They ask for a measurement uncertainty at a stage, where there is none:
  it belongs to a gauging, and differs from one to the next. Hence a
  value for each new gauging, and bands without it.
- Two components cannot both have a free scale, so the known one is
  absolute.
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
- The measurement error of a gauging yet to be made is not known, so the
  default prediction limits leave it out. BaRatin makes the same choice
  for its total uncertainty.

**What it leaves open.**

- The limits treat the estimated scatter as known.
- For a two-segment curve, rounds after the first start from the
  breakpoint the first found, and fall back on the full search only if
  that fails. The bootstrap is still several times slower than with known
  weights.
- The same machinery could estimate the power in `var_power()` for every
  fitting function, and retire `nlme::gnls()`.
- A percent (`measurement_pct`) and relative weights are questions for
  the January 2027 meeting: the Thompson's record gives a percent at two
  standard deviations, so a percent would have to say which it means. For
  now it is an expression in `data`:
  `measurement_sd = uncertainty_pct / 100 * discharge / 2`.
- Whiskers on the gaugings in `plot()`, showing their `measurement_sd`.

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
- `bam_available()` is exported, so that vignettes and a user's script
  can ask whether a Bayesian fit can run without reaching into the
  package with `:::`. The Bayesian examples are in `\dontrun{}`: they
  need BaM, which no check machine has, and take about 25 s each where
  it is installed. The vignette shows their output. BaM is
  found where RBaM records it, in its file under
  `tools::R_user_dir("RBaM", "config")`, not through RBaM's unexported
  objects, which CRAN does not allow and RBaM could rename.
- The four runs go side by side, or two at a time when
  `_R_CHECK_LIMIT_CORES_` is set, since a CRAN check allows two
  processes.
- A Bayesian fit needs two gaugings, where least squares needs more than
  the curve has parameters: the priors stand in for the gaugings there
  are not. One gauging is refused, since it says nothing of the
  scatter, and the sampler does not settle on it.
- BaM runs four times for a fit, each run a chain with its own folder
  and its own seed, all from the same starting values. `n_draws` is what
  each run keeps, as iterations are counted in Stan and PyMC, so `draws`
  has four times as many rows, and says which `chain` a draw is from. It
  was the total at first, rounded up to a multiple of four, so that 50
  gave 52.
- The default is 250 a run, 1000 in all. Stan and PyMC keep 1000 a run,
  but their draws are nearly independent and BaM's are not, so the
  count that compares is the independent draws: at least 400 in all is
  the usual advice (Vehtari et al., 2021). On the Sauze fits of the
  documentation 125 a run gave 380 to 410, with nothing to spare, and
  250 gives about 700, in 5 to 10 seconds with the runs side by side.
- The fit checks the sampling itself: the split R-hat and the effective
  sample size of every sampled parameter, kept in `diagnostics`. It
  warns, in words that do not need either term, when an R-hat is above
  1.05 or an effective sample size below 100. `plot_trace()` draws the
  chains.
- A run is 200 iterations for each draw kept: the first fifth is burnt,
  and one in 160 of the rest kept.
- The four runs go side by side where the processx package is
  installed, and one after another where it is not, which takes about
  four times as long for the same draws. processx is in Suggests, so
  nobody has to install it.
- Four ways of running them side by side were timed on the Sauze fit of
  the documentation: processx, sys, a cluster from `parallel`, and base
  R's `system2(wait = FALSE)`. All took the same time, about 7 seconds
  against 27 one after another, and gave the same draws. They differ in
  what they know of a run once it has started.
  - Base R keeps no handle on it. Whether it has finished can only be
    read from what BaM prints, a BaM that fails never prints its last
    line, and nothing can stop it if the fit is interrupted.
  - `parallel`, and future, mirai and callr likewise, start R sessions
    to run R code. Here four of them would do nothing but wait for BaM,
    and the session that called them waits too, so the progress bar
    could not move.
  - sys does the job, with no dependencies of its own: it gives a
    process id and, once, an exit status.
  - processx gives an object for each run that says whether it is alive
    and how it ended, and stops what it started when the fit is
    interrupted or R closes. cmdstanr runs Stan's chains with it, which
    is this same job. It comes with testthat, devtools and the tidyverse,
    so most users have it. sys would be the choice if its two
    dependencies, ps and R6, were ever unwelcome: the change is a dozen
    lines in `run_chains()`.
- `progress` shows a progress bar, read from the count of iterations
  BaM writes as it goes. Its default is `rlang::is_interactive()`: on at
  the console, off in a script, a vignette or a test.
- `curve_parameters` is the draw with the highest posterior density.
- Prediction limits are exact percentiles of the mixture of normal
  distributions the draws give, found by bisection, not simulated.
- The sampler has one setting, `n_draws`. RBaM writes BaM's
  configuration files and this package runs the program, since RBaM's
  own runner cannot pass it a seed.
- The diagnostics are written here, in base R, from Gelman et al. (2013):
  a new dependency for two statistics is not worth it.
- Parameters with a flat or uniform prior start the sampler from the
  least-squares fit of the same curve.

**Why.**

- Computing from the draws means a saved fit works without BaM, BaM is
  run only to sample, and BaM's own prediction machinery is not needed.
- BaM reports a failure on the console and exits as if it had succeeded,
  and RBaM passes it a `~` it cannot read. A stale folder would give the
  previous fit's results back without complaint.
- Simulated prediction limits from 500 draws flicker from stage to stage.
- The reader this package is for cannot judge a trace, and will not load
  another package to compute a diagnostic. Left to "look at the trace",
  a fit that had not settled went unnoticed: with the default priors on
  the Thompson gaugings, the width of the 95% limits at a stage of 10 m
  ran from 189 to 255 from one seed to the next, against 269 by least
  squares. Chains cannot be compared without several, hence four.
- BaM changes one parameter at a time, and a power law's parameters are
  correlated at about 0.99, so successive iterations are much alike. At
  20 iterations a draw, the earlier setting, the documented Sauze fits
  had R-hat up to 1.36 and as few as 9 effective draws in 500. At 200
  they have R-hat below 1.03 and some 290 to 420 effective draws, in
  about 26 seconds. Burning a fifth, not BaM's half, gave about a third
  more effective draws for the same time: the chains start at the
  least-squares fit or the middle of the priors, so there is little to
  forget.
- The thresholds are the conventional loose ones. Stricter ones would
  warn on fits whose limits are sound to the precision anyone reads
  them at.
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

- A single power law with the default priors does not settle in
  reasonable time (Thompson: R-hat of 1.1 to 1.3 and 13 to 36 effective
  draws after 24 seconds, and no better for running twice as long), nor
  with a prior on the exponent or the offset alone. It settles at once with the exponent
  held at a number. So a default call warns. A sampler that moves the
  parameters together would cure it, and BaM has none.
- Every chain starts from the same values. Chains started apart would
  catch a posterior with several separate regions, which these can all
  miss.
- The chains run one after another. Side by side would be about four
  times quicker, and needs a handle on each process, which base R does
  not give on every platform.
- The diagnostics are the plain ones, not the rank-normalised ones of
  Vehtari et al. (2021), which packages such as posterior compute from
  `fit$draws`.
- The burn-in, the thinning and the adaptation of the sampler cannot be
  set. `n_draws` only lengthens the run.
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
- The fits take a hydraulic control for each segment, as `control`,
  or `control_lower` and `control_upper`. The scatter's priors are flat
  over the positive numbers and are not arguments; the fit records them
  in `fit$priors`.
- The controls work in metres and cubic metres per second, since their
  formulas take gravity as 9.81, and `?controls` says so first.
  Elsewhere the units are the user's.
- A channel's roughness is `strickler` or `manning`, one of them and by
  name. A single `roughness` took a Manning's n of 0.035 as a Strickler
  coefficient without complaint. A value far on the wrong side of 1 for
  its kind is refused, and an angle at or below 2 pi, the most an angle
  in radians can be, warns that angles are in degrees.
- A weir's discharge coefficient is `discharge_coef`: `coef` is R's
  word for a fit's estimates.
- `control_generic()` is the control of no particular kind, taking the
  power law's three priors as they are. The word after `control_` always
  names a kind of control.
- `control_*()` functions follow BaRatin's formulas and default values,
  one shape each. Shapes are not mixed.
- The coefficient's prior is lognormal, by first-order propagation of the
  quantities' relative uncertainties. BaRatin's is normal.
- `elicit()` takes percentiles. With three, it fits by maximum likelihood
  on the four intervals they cut the line into.
- The defaults are the defaults of `control_generic()`'s arguments, in
  plain sight: flat for the activation stage, flat and positive for the
  coefficient, uniform from 0 to 4 for the exponent. A quantity of a
  control that is not known is flat too. The fit names the parameters
  left at their defaults in a message.
- The fitting functions have no default control: `control`,
  `control_lower` and `control_upper` must be given, and
  `control_generic()` says that nothing is known. A Bayesian fit is for
  bringing in what is known of the river. With flat priors throughout,
  the Thompson fit gave 43 independent draws from 1000 and a warning,
  and least squares is then the better tool.
- A flat `activation` in `control_upper` is an error that says what to
  write: nothing else holds the breakpoint.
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
- Three percentiles over-determine a two-parameter family. Several fits
  were tried on values that conflict. Least squares on probabilities,
  SHELF's method, ignores an outer value entirely. Least squares on the
  values holds the tails and gives up the middle, and depends on the
  scale. The likelihood of the binned probabilities does not depend on
  the scale and keeps the bulk, which is what a prior is for. A weighted
  version (Fung, 2022) can hold a tail, for whoever chooses weights; that
  is for recovering a distribution from a table of return levels, not for
  a prior. Whatever the fit, the message giving its percentiles is the
  safeguard: the values can then be restated.
- With the default priors, a Bayesian fit is the counterpart of the
  least-squares fit, and each piece of hydraulic knowledge tightens it.
- A message, not a warning: a warning on every default fit teaches people
  to ignore warnings.
- A flat prior on the breakpoint gives an improper posterior: beyond the
  gaugings the likelihood does not depend on the breakpoint. No
  reparameterization changes that. Where the gaugings locate the
  breakpoint the sampler stays there in practice (Sauze, 38 gaugings);
  on 12 of them it went to hundreds of metres. The first answer, a
  default uniform over the gauged stages, made a prior of the data. The
  second, a warning when the breakpoint left the gauged stages, came
  after the fit, to a reader who could not tell what to do about it. An
  error before the fit says what to write.

**What it leaves open.**

- `rc_powerlaw2_bayes()` only checks that the breakpoint's prior is not
  flat. A prior with limits far beyond the gaugings is accepted, and
  leaves the breakpoint as free as a flat one within them.
- Gravity is fixed at 9.81, and the quantities are taken as independent.
- BaRatin's other controls (trapezoidal and circular sections, compound
  weirs) are not power laws in the depth, and need BaM's free-form model.
- Weights on several shapes, to widen the exponent's prior.
- Drawing the prior curve, which BaRatin recommends checking.

**How the priors reach a fit.** Through arguments named for what they
are priors on, each with its default in the signature.

- At first `priors_1seg()` and `priors_2seg()` turned controls into a
  list named `a`, `b`, `c`, which could also be written by hand, and the
  fit took it as `priors`. The layer only renamed, and a hand-written
  list had to be checked against the model. A control per segment
  cannot name a parameter the curve lacks.
- The scatter's priors were hard-coded as flat, then entries of that
  list (`sd_intercept`, `sd_slope`). Putting them in `var_prop()` and
  `var_linear()` was considered: a mismatch could not be written, but
  the schemes are shared with the least-squares fits, where the default
  could be neither a prior nor a `NULL` with two meanings. Two arguments
  on the fit, an intercept and a slope, would offer an intercept under
  `var_prop()`, which has none.
- One argument, `prior_variance`, was built next: a single prior, or a
  list of `intercept` and `slope` under `var_linear()`. It had no
  default that meant the same under every scheme, and needed a list.
- The knot was two needs pulling apart: a prior's meaning depends on the
  scheme, so it belongs with the scheme, and the scheme is shared with
  least squares. It was cut by separating two aims. The priors are
  *visible* now: flat, said so in the help, and recorded on the fit.
  They will be *specifiable* later, inside the scheme, as in
  `var_linear(intercept = , slope = )`, with a default that is a plain
  word for "estimated from the gaugings alone", which is neither a prior
  nor a `NULL` and means the same in both kinds of fit. Adding those
  arguments breaks nothing.
- `control_generic()` was `control_powerlaw()`, named for the model's
  formula where its siblings are named for a kind of control.
- The arguments were `prior_curve`, `prior_lower` and `prior_upper` for
  a while, to say they hold priors beside `variance`. Once a variance
  scheme is to carry a prior too, `variance` holds one without being
  named for it, and the `prior_` prefix marks only some of the
  arguments that hold priors. So they are named for what they are: the
  control. The least-squares fits' settings for `nls()`, which were
  `control`, became `nls_control`.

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
  on. The bootstrap's settings go in `method_boot()`; see below.
- `na_action` says what to do with a gauging that has a missing stage,
  discharge or `measurement_sd`: `"error"`, the default, or
  `"drop"`, which says how many it dropped. Missing stages and
  discharges used to be dropped without a word, and a missing variance
  dropped the gauging from the fit while the fit went on reporting it:
  19 of the Thompson's 93 gaugings fitted, 93 reported. R's third
  choice, `na.exclude`, which keeps a row of `NA` in the residuals for
  each gauging left out, was not added: a fit's `gaugings` already
  holds the ones it used, and a third choice can be added when it is
  needed. The argument is `na_action`, not R's `na.action`: that one
  takes a function and this one a word, and the package's other
  arguments are spelt with underscores.
- No function takes a seed for R's random numbers: call `set.seed()`
  first. A seed argument that calls `set.seed()` resets the user's stream
  as a side effect. BaM is a separate program with its own generator,
  so a Bayesian fit draws a seed for each of BaM's runs from R's stream,
  and `set.seed()` governs those fits too. A test checks it.
- Every fit has `method = "boot"`, from one function, `boot_limits()`: it
  refits with the function named by the fit's class and the arguments in
  `settings`. The scatter of a new gauging comes from the fit's variance
  scheme and residual standard error, as for the delta method, so the two
  methods' prediction limits differ only in the curve's uncertainty.
- `method` in `predict()` is an object built by a small function, as
  `variance` is: `method_delta()`, the default, and `method_boot()`,
  which holds the bootstrap's settings (`B`, `max_tries_factor`, `type`).
  The strings `"delta"` and `"boot"` are shorthand for the two with their
  defaults. `B` used to pass through `...`: it was not in the signature,
  and was an error under the delta method. It is in `method_boot()`
  only, not beside it as well, so there is one place to look. The
  function is not `boot()`, which is the name of the function in the
  boot package that ships with R. There is no seed setting: see above.
- `method_boot(type = )` says what is resampled. `"cases"`, the default,
  resamples the gaugings, and assumes nothing of the scatter.
  `"parametric"` keeps the stages and draws each discharge from the
  fitted model, normal about the curve with the standard deviation the
  fit gives that gauging (lognormal for `rc_powerlaw_log()`). It needs
  nothing a fit does not already hold, so it works for every kind of
  fit and every variance scheme.
- A normal draw can fall below zero where the scatter does not vanish
  with the flow, and the power-law fits refuse a negative discharge. For
  a power law, such a draw is drawn again (the normal is cut off at
  zero). Polynomial and loess fits, which take any discharge, draw
  without the cut. This is open, for the meeting of January 2027. The
  cut adds the one thing known that the model leaves out, and keeps the
  fits' check on their input, but it raises the draws at the lowest
  gaugings: under `var_const()` on the Thompson, 2.4% of the normal at
  the lowest gauging is below zero, which raises the mean of its draws
  by 3%; 2 of the 93 gaugings lose more than 1%. The alternatives: pass
  the negative discharge to the refit, which follows the fitted model
  to the letter but needs the fits to take a negative discharge; or set
  it to zero, a gauging of no flow, which goes with taking such a
  gauging as censored at zero (see "Gaugings of no flow").
- The parametric bootstrap keeps the stages, as the textbook one does:
  the stages say nothing of the curve's parameters, and the delta
  method's limits are for the gauged stages too. Resampling the stages
  first, then drawing a discharge at each, was tried (December 2026).
  On the Thompson's 93 gaugings the confidence limits agree within
  about 1%. With 8 of them it brings back what the parametric bootstrap
  is there to avoid, a resample that misses the lowest or highest
  gaugings: 26 to 160 failed fits per 1000 against 0 to 10, and limits
  at the lowest stage 2 to 7 times as wide. With an invented gauging of
  no flow under `var_prop()`, the upper limit at its stage is 3.9
  against 0, and 38.6 resampling gaugings: that gap comes from drawing
  discharges from the fitted model, not from keeping the stages.
- With few gaugings the bootstrap's confidence limits, being
  percentiles, are narrower than the delta method's, which use a t
  quantile: about a quarter narrower with 8 gaugings and the stages
  kept. Not addressed.
- Not built: resampling residuals (`type = "residuals"`), which sits
  between the two and has no clear form where the scatter changes with
  the flow; and prediction limits from simulated gaugings
  (`prediction = "mixture"`) in place of adding variances. Both were in
  the first sketch of `method_boot()`, and can be added to it.
- `measurement_sd` is evaluated in `data`, as `discharge` and `stage`
  are. The arguments about new gaugings (`new_stage`, `new_discharge`,
  `new_date`, `new_measurement_sd`) are evaluated in `new_data`, in
  `predict()`, `residuals()`, `plot()` and `plot_time()`. It is
  `new_data` and not `data` so that it cannot be taken for the gaugings
  the curve was fitted to.
- Nothing inside a variance scheme is evaluated in `data`. A scheme is an
  object in its own right, which can be made in one place and used in
  another, so an expression captured inside it would take its meaning
  from whichever fit's `data` it later met.

## What a fit contains

**Decision.** Every fit has `gaugings`, `curve_parameters` and `settings`, and, where
it takes a `variance` argument, `variance`; see `?rating_curve`. Other
elements, such as `model`, `rse`, `weights_used` and `irls`, depend on how
the fit is computed, and are documented as liable to change. Users get
fitted values, residuals and parameters through `fitted()`, `residuals()`
and `coef()`. `coef()` orders a two-segment curve by segment, then the
breakpoint, whichever way it was fitted, and lists all seven of its
parameters. One of them is not estimated by least squares but follows
from the others, `a2` where the upper segment replaces the lower and
`c2` otherwise; it was left out at first, so a least-squares fit listed
six where a Bayesian one listed seven. It has no standard error, and nor
has the breakpoint, whose approximation fails at the corner.

- `curve_parameters` holds the parameters of the *curve* only, as a named list with one
  element per parameter type and, for multi-segment curves, one value per
  segment. Elements may differ in length, where a configuration fixes a
  parameter. `coef()` flattens it.
- Parameters of the *scatter*, such as the power estimated under
  `var_power()`, are not curve parameters: they live in the variance
  scheme, `fit$variance`.
- The scatter's parameters are named for the standard deviation they
  give a gauging, one family throughout: `intercept + scale * flow^power`.
  `var_prop()` estimates `scale`, `var_linear()` `intercept` and `scale`,
  `var_power()` `scale` and `power`, and `var_const()` `sd`, which reads
  better alone than `intercept`. `sd + cv * flow` was considered: under
  `var_linear()` neither is the standard deviation nor the coefficient
  of variation of anything. These are the names in print, in a Bayesian
  fit's `draws`, `diagnostics` and `priors`, and in the help. Inside,
  `fit$variance$scatter_sd` still holds them as `g1` and `g2`.
  `coef(fit, "variance")` returns them, as nlme's `coef()` returns the
  parameters of a variance function. `component` comes before `...`
  there, against the package's rule, so that it can be given so.
- `print()` shows everything a fit estimated. `summary()` returns the
  fit, so that the call an R user reaches for prints the same thing: a
  second object to dig results out of was not wanted.
  The call, as typed; the curve, with estimates and standard errors;
  the scatter; and the gaugings' root-mean-square departure from the
  curve in percent, which reads the same for every fit. R-squared was
  not used: it is about 0.99 for any rating, and scored the
  constant-variance fit of the Thompson above the proportional one.
  A Bayesian fit shows posterior standard deviations, its priors and
  the sampler's checks.
- `print()` ends with notes on what a practitioner would want pointed
  out and may not know to look for (`fit_notes()`): an exponent no
  hydraulic control gives, or at a bound, and a polynomial or loess
  curve that falls as the stage rises among the gaugings. Notes, not
  warnings: the fit is what was asked for, and a warning at fitting
  would be gone by the time the fit is read.
- What print shows comes from functions: `coef()`, `vcov()`, `nobs()`
  and `residuals()`. `vcov()` leaves a parameter held at a number as
  `NA`, and the breakpoint of a least-squares two-segment fit too, since
  the approximation behind it does not hold at the corner.
- `model`, the underlying model object, is kept out of the interface
  because the engine is expected to change, for example to likelihood
  fitting when variance schemes are combined.
- `settings` records the arguments as given, so that a fit can be refitted
  (the bootstrap does this).

**Dates.** A fit keeps the `date` of each gauging, if given, as a column
of `gaugings`. It plays no part in the fit.

- `plot()` first took the dates itself, which left the user to line them
  up with the gaugings the fit kept. The fit already does that for stage
  and discharge.
- Only `date` is kept, not any column the user names. It is the one
  extra column with a defined use: `plot_time()` for a shift in the
  rating, and `colour_by` for the season (Paul Whitfield's scheme). A
  general way to carry columns can come with a second use.
- Residuals over time have their own function, `plot_time()`, as the Q-Q
  plot does. They were first `plot(against = "date")`, which needed an
  error for the plot of the curve and a note that limits are not drawn:
  signs of a different plot, not an option of this one.

## Output of `predict()`

**Decision.** `predict()` returns a tibble with the same columns whatever the
model, method or variance scheme: `stage`, `fit`, and, when asked for,
`ci_lwr`/`ci_upr`, `pi_lwr`/`pi_upr` and `pred_sd`. A quantity that cannot
be computed is `NA`, not a missing column. `pred_sd` is the prediction
standard deviation, of a new gauging about the fitted curve, and not the
standard error of the curve. It is in the units of discharge: for a fit on
the log scale it is the standard deviation of the lognormal distribution
the fit implies for a new gauging.

- The column `pred_sd` is asked for with `include_pred_sd = TRUE`. The
  argument was `pred_sd`, which read as the standard deviation itself,
  and more so beside `new_measurement_sd`, which is one.
- `new_measurement_sd` changes nothing unless `predlev` or
  `include_pred_sd` asks for something it is part of, and says nothing
  then: it is a property of the gaugings passed in, not a request.

- `new_stage` is the second argument, so `predict(fit, c(1, 3, 6))` works.
  It was after `...`, which forced the name on the argument every call
  gives.
- The last column, `extrapolated`, marks stages outside the gaugings, as
  `rating_table()` already did. A warning was the alternative; a column
  travels with the numbers into whatever table they end up in.
- `rating_table(fit)` works with no other argument: steps of 0.01 from
  the round stage at or below the lowest gauging, since a rating table
  is read at round stages, in metres or feet alike. A step that would
  give more than 10 000 rows is refused, which catches a stage in
  centimetres. A table is what gets used downstream, so it warns where
  its discharge falls as the stage rises or is below zero.
- A loess fit has prediction limits like any other: the curve's standard
  error and the scatter of a gauging, added as variances, on loess's
  own equivalent degrees of freedom. They were once `NA`, which left
  one fit unable to check a new gauging.
- A level is checked in one place, `check_level()`, and a percentage
  given for one (95 for 0.95) is answered with the fix.
- At or below a power law's offset the discharge is zero, not `NaN` or an
  error. Delta-method confidence limits are zero there, since the curve
  is flat; prediction limits are those of a gauging about no flow under
  the variance scheme (zero when proportional). The bootstrap and the
  Bayesian fits need no rule: each resample or draw has its own offset.
- One function, `predict_rows()`, does this and the `NA` rows for every
  method, so the methods cannot drift apart.
- The least-squares fits share one `predict()` method, and one function
  for the delta method, `delta_limits()`. On the scale the model is
  fitted on, a limit is the curve plus or minus a t quantile times a
  standard deviation: the curve's standard error for confidence limits,
  and that with the scatter of a gauging (`scatter_sd()`), added as
  variances, for prediction limits. Only the standard error differs from
  model to model, and `curve_se()` gets it: from investr for `nls()` and
  `lm()`, from `predict()` for loess, and from the gradient for
  `nlme::gnls()`. Each kind of fit once had a method of its own, and the
  same arithmetic was written out five times.
- A negative stage is a stage like any other. `NaN` for one was
  considered: but stage is measured from a datum chosen for the gauge,
  so its sign means nothing. Two of the Sauze gaugings are at negative
  stages, and the Thompson's fitted offset is -1.30 m, so its curve
  carries flow at stages below zero.
- Limits are given as the model has them, and not clipped at zero.
  Under `var_const()` a gauging scatters by the same amount at any flow,
  so prediction limits at a dry stage are symmetric about zero, and
  confidence limits near the offset can dip below it. That is what the
  model says, and a sign that it does not suit low flows.

**Why.** Results from different approaches then stack with `rbind()`. Tables
are always tibbles, and the package imports from tibble so that loading it
loads tibble: otherwise a tibble behaves like a data frame (printing, `[`,
partial matching with `$`) until something else loads tibble, and the same
script can behave differently from one session to the next.

## Power laws that do not converge

**Decision.** `fit_from_offsets()` fits a one-segment power law from the
usual starting offset, and if `nls()` fails, once more from the best
offset on a grid. If that fails too, the error is the package's own: it
says whether the gaugings are fitted better the lower the offset is put,
and what to do (give `offset`, or try another curve), with what `nls()`
said at the end.

**Why.** With few gaugings or much scatter the default start failed on a
few fits in a hundred in simulation, with "singular gradient", which
tells a practitioner nothing. The second start rescues about a third of
those. Most of the rest have no best offset at all: the fit improves
without end as the offset falls, and no start would help, so the message
says so.

## Gaugings of no flow

**Decision.**

- Every power-law fit takes gaugings with a discharge of zero. What one
  says depends on the scatter the variance scheme gives where there is
  no flow.
- Where the scatter vanishes with the flow (`var_prop()`, `var_power()`,
  the log scale), the gauging is exact: the offset is at or above its
  stage. The gaugings with flow are fitted, and if they put the offset
  lower, they are fitted again with the offset held at the highest stage
  with no flow. A gauging with flow at or below that stage is an error.
- Where scatter is left at no flow (`var_const()`, `var_linear()`, and
  any fit given `measurement_sd`), the gauging is fitted like any other, and the
  curve in the least squares gives no flow at or below the offset. There
  is no bound and no error: a flow below a stage with none can be
  scatter.
- The gauging stays in `gaugings` either way, with a residual of zero
  where the curve gives no flow, and `NaN` for a scaled or percent one.
- The bootstrap of the gaugings resamples those of no flow with the
  rest, so its limits allow for the fits made without one: at a stage
  with no flow its upper limit is above zero. That is left as it is: the
  gauging is one observation, and the resamples say what rests on it.
  The parametric bootstrap keeps every stage, so an exact gauging of no
  flow is in every resample, and its limits there are zero.
- `rc_powerlaw2()` does the same for the offset of its lower segment,
  through the same code. For that it has an `offset` argument, as
  `rc_powerlaw()` has, which holds the lower offset at a given stage.
- The Bayesian fits pass a gauging of no flow to BaM with the rest.
  Under `var_prop()` the likelihood keeps the offset at or above its
  stage, and a gauging with flow at or below it is the same error as in
  least squares. Under `var_const()`, and where the gauging has a
  `measurement_sd`, it is a gauging like any other.
- Open, for the January 2027 meeting: under `var_linear()` a Bayesian
  fit takes a gauging of no flow that the curve fits as a sign of little
  scatter at no flow, and draws the intercept towards zero (Thompson
  with one below the offset: intercept 0.2 without it, 0.0 with). Least
  squares leaves such a gauging out of the scatter. Treating a gauging
  of no flow as censored at zero (it says the flow was not above zero)
  would give one rule for every scheme and both kinds of fit, but is
  not least squares, and BaM cannot do it.

**Why.**

- A gauging of no flow is the best evidence there is for the offset, and
  the fits used to fail on it with an error from `nls()`.
- Under proportional scatter its variance is zero, so its weight in the
  least squares is infinite. An infinite weight means the curve passes
  through the point, which is the bound on the offset.
- The exactness is the scheme's, not the gauging's. Making it a rule for
  every scheme would be too strict: under `var_linear()` a small flow
  where the curve gives none is ordinary scatter.
- A bounded fit was checked to lie on the bound, where it is the fit
  with the offset held (Thompson, bounds of -0.5), so the code for a
  held offset does the work.
- A gauging of no flow that the curve fits exactly is left out of the
  estimate of the scatter under `var_linear()` and sums: counted in, it
  drives the intercept to nothing.
- BaM has no proportional scatter: it is BaM's linear scatter with the
  constant confined to a sliver above zero. The sliver now stops short
  of zero (half to one millionth of the median discharge). A gauging of
  no flow that the curve fits has a density of one over the constant,
  which grew without limit as the constant fell, and the draw with the
  highest posterior density, which is the fit's estimate, was being
  picked by the constant, not by the curve.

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
- `breakpoint` holds the breakpoint at a stage. Left out, the breakpoint
  is estimated, within `breakpoint_range` and from `breakpoint_start`.
  Giving `breakpoint` with either of the others is an error, since
  nothing is left to search for.
- A breakpoint or offset that is given is known: it is put into the
  model formula as a number, so it is no parameter of the model, takes
  no degree of freedom and widens no limit. It was once left in as a
  parameter boxed between equal bounds, which gave the same curve but
  charged a degree of freedom and widened the limits for a quantity
  that was not estimated.
- These were `kstart`, `kfixed` and `kbounds`, which did the same.
  `kfixed = TRUE` changed what `kstart` meant, from where to start to
  where to stay, and the tidyverse design guide's advice is that one
  argument should not change how another is read. Now no argument does:
  two of them go unused when the third is given, and that is refused.
  A number given for the breakpoint holds it, as one given for `offset`
  does. A `breakpoint()` helper to hold all three was considered: it
  would keep the same split inside it, and add a function to learn.
- With `measurement_sd` or `var_linear()` the fit goes in rounds. The
  first searches from every start, and later ones start from the
  breakpoint of the round before. Once they settle, the fit is searched
  for from every start again, under the same variances, and that fit is
  kept: `breakpoint_search` is then a whole search under the final
  variances, and a better fit elsewhere is not missed. If it is another
  fit, the rounds go on without warm starts.
- The fit's record of the search is `breakpoint_search`, with the
  starting value in `start`. In formulas and in `coef()` the breakpoint
  is still `k`, as the offset is `c` there.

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
