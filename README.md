
<!-- README.md is generated from README.Rmd. Please edit that file -->

# CSHShydRometry

<!-- badges: start -->

[![R-CMD-check](https://github.com/CSHS-CWRA/CSHShydRometry/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/CSHS-CWRA/CSHShydRometry/actions/workflows/R-CMD-check.yaml)
[![Codecov test
coverage](https://codecov.io/gh/CSHS-CWRA/CSHShydRometry/graph/badge.svg)](https://app.codecov.io/gh/CSHS-CWRA/CSHShydRometry)
[![License:
MIT](https://img.shields.io/badge/license-MIT-blue.svg)](https://cran.r-project.org/web/licenses/MIT)
<!-- badges: end -->

A rating curve turns a river’s stage (its water level, which is easier
to record continuously) into discharge (the flow, which is not). It is
fitted to gaugings: occasions when both were measured. This package fits
rating curves by a range of statistical methods, and calculates
uncertainty associated with them.

## Installation

The package is not on CRAN yet. Get it from GitHub:

``` r
remotes::install_github("CSHS-CWRA/CSHShydRometry")
```

## A first rating curve

The package comes with 93 gaugings from the Thompson River (Water Survey
of Canada station 08LF051), with `stage` in meters and `discharge` in
cubic meters per second. Rating curves are drawn with stage on the
vertical axis:

``` r
library(CSHShydRometry)
plot(stage ~ discharge, data = thompson)
```

<img src="man/figures/README-plot-data-1.png" alt="" width="100%" />

The classic rating curve is a power law, $Q = a (h - c)^b$, relating
discharge $Q$ to stage $h$, where $c$ is the offset: the stage at which
the flow would stop. `rc_powerlaw()` fits it by least squares. These
gaugings scatter more at higher flows, so we let the standard deviation
of the scatter grow in proportion to the flow, with `variance = "prop"`:

``` r
fit <- rc_powerlaw(discharge, stage, data = thompson, variance = "prop")
coef(fit)
#>         a         b         c 
#> 52.465113  1.880142 -1.303677
```

## Confidence and prediction limits

`predict()` evaluates the curve at the stages you give it. Ask for a
confidence level to get limits for the curve itself, and a prediction
level to get limits for a new gauging:

``` r
predict(fit, new_stage = c(1, 3, 6), conflev = 0.95, predlev = 0.95)
#> # A tibble: 3 × 6
#>   stage   fit ci_lwr ci_upr pi_lwr pi_upr
#>   <dbl> <dbl>  <dbl>  <dbl>  <dbl>  <dbl>
#> 1     1  252.   249.   255.   232.   272.
#> 2     3  816.   806.   826.   750.   882.
#> 3     6 2205.  2178.  2232.  2027.  2383.
```

Leave out `new_stage` to cover the range of the gaugings, which is handy
for plotting:

``` r
band <- predict(fit, conflev = 0.95, predlev = 0.95)
plot(stage ~ discharge, data = thompson, col = "grey50")
lines(stage ~ fit, data = band)
lines(stage ~ pi_lwr, data = band, lty = 2)
lines(stage ~ pi_upr, data = band, lty = 2)
```

<img src="man/figures/README-band-1.png" alt="" width="100%" />

The dashed lines are the 95% prediction limits. The confidence limits,
in `ci_lwr` and `ci_upr`, sit almost on the curve at this scale, and are
not shown.

## Other models

Every model has an `rc_*()` function, and swapping one for another
changes one line:

- `rc_powerlaw()`: a power law, fitted on the original scale.
- `rc_powerlaw_log()`: a power law, fitted on the log-log scale.
- `rc_poly()`, `rc_loess()`: a polynomial, or a smooth curve.
- `rc_powerlaw2()`: two power laws joined at a breakpoint (below).
- `rc_powerlaw_bayes()`, `rc_powerlaw2_bayes()`: the same power laws by
  Bayesian inference, with priors from the hydraulic controls (below).

`predict()` gives back the same columns for every model, so results from
different models line up:

``` r
fit_poly <- rc_poly(
  discharge,
  stage,
  data = thompson,
  variance = "prop"
)
predict(fit, new_stage = 3, conflev = 0.95)
#> # A tibble: 1 × 4
#>   stage   fit ci_lwr ci_upr
#>   <dbl> <dbl>  <dbl>  <dbl>
#> 1     3  816.   806.   826.
predict(fit_poly, new_stage = 3, conflev = 0.95)
#> # A tibble: 1 × 4
#>   stage   fit ci_lwr ci_upr
#>   <dbl> <dbl>  <dbl>  <dbl>
#> 1     3  812.   802.   821.
```

## Two-segment curves

Where the river’s control changes, say when the water rises out of the
channel onto a floodplain, one power law is not enough. `rc_powerlaw2()`
fits two power laws that meet at a breakpoint stage, estimated along
with them. The Ardèche at Sauze, from the RBaM package, is such a river;
each of its gaugings comes with a reported standard uncertainty, which
gives its variance:

``` r
sauze <- sauze()
fit2 <- rc_powerlaw2(
  discharge, stage,
  data = sauze,
  variance = var_spec(sauze$uncertainty_sd^2)
)

plot(stage ~ discharge, data = sauze, col = "grey50")
lines(stage ~ fit, data = predict(fit2))
abline(h = fit2$curve_parameters$k, lty = 3)
```

<img src="man/figures/README-twoseg-1.png" alt="" width="100%" />

The dotted line marks the estimated breakpoint. The curve has a corner
there, so for limits near it, use
`predict(fit2, conflev = 0.95, method = "boot")`: the default delta
method is fast, but unreliable at the corner.

## Gaugings with known uncertainty

The Sauze fit above uses the reported uncertainties only for their
shape: which gaugings to trust more. To take them at their word, and
estimate the scatter they do not account for, add a variance scheme to
them:

``` r
fit3 <- rc_powerlaw2(
  discharge, stage,
  data = sauze,
  variance = var_spec(sauze$uncertainty_sd^2) + var_prop()
)
fit3$variance
#> Variance: specified, for 38 gaugings, plus scatter with standard deviation proportional to the flow (estimated: 0 + 0.0573 * flow)
```

Such a fit has prediction limits, which `var_spec()` alone does not.

## Bayesian fits

`rc_powerlaw_bayes()` and `rc_powerlaw2_bayes()` fit the same curves by
Bayesian inference, following the BaRatin method: what you know of the
river’s hydraulic controls goes in as priors. That helps most where
gaugings are few or the curve must reach beyond them. The sampling is
done by BaM, a separate program: install the RBaM package, then run
`install_bam()` once. Neither is needed for the other fits.

``` r
set.seed(1)
priors <- priors_2seg(
  lower = control_powerlaw(
    activation = elicit(-1.5, 0, family = "normal"),
    coefficient = elicit(10, 250, family = "lognormal"),
    exponent = elicit(1.4, 1.6, family = "normal")
  ),
  upper = control_channel_rect(
    activation = elicit(0, 2, family = "normal")
  )
)
fit_bayes <- rc_powerlaw2_bayes(
  discharge, stage,
  data = sauze,
  priors = priors,
  variance = var_spec(sauze$uncertainty_sd^2) + var_linear()
)
#> Default priors used:
#>   a2  flat, positive
#> Give your own where you can; see ?priors.
predict(fit_bayes, new_stage = c(0, 2, 5), conflev = 0.95)
#> # A tibble: 3 × 4
#>   stage    fit ci_lwr ci_upr
#>   <dbl>  <dbl>  <dbl>  <dbl>
#> 1     0   11.7   10.1   12.4
#> 2     2  304.   282.   320. 
#> 3     5 1575.  1456.  1717.
```

The message names the prior left to its default. See
`vignette("bayesian")`.

## Learn more

The [package website](https://cshs-cwra.github.io/CSHShydRometry/) has
the full reference and the vignettes:

- `vignette("fitting")`: choosing gaugings, looking at their scatter,
  and every way the package fits a curve.
- `vignette("uncertainty")`: confidence and prediction limits, what they
  assume, where they mislead, and checking new gaugings against a curve.
- `vignette("screening")`: using the field-visit record to question
  gaugings before fitting.
- `vignette("bayesian")`: Bayesian fits, and making priors from what is
  known of the hydraulic controls.

The methods, their assumptions and their limitations are reviewed in a
companion manuscript, which uses this package for its examples:

Coia, V., Moore, R. D., and Whitfield, P. H. (in preparation).
Statistical approaches for quantifying the relationship between stream
discharge and stage for stable channel conditions: principles,
assumptions and limitations.

## Related publications

Hydrometry is a big topic with lots of relevant pieces. Here is a list
of some of these pieces, and why it’s a good idea to read them.

- Moore, R. D., and Whitfield, P. (2026). Quantifying stage-discharge
  relationships for producing streamflow data: a review of hydraulic
  principles, models, and applications. *Confluence: Journal of
  Watershed Science and Management*, 8(2), 26 pp.
  <https://doi.org/10.22230/jwsm.2026v8n2a73>

  This covers the hydraulic principles that give rise to rating curves.
  Read it to get a better idea of which model suits your station, which
  gaugings to use when fitting the curve, and what to look for when
  checking their quality.

## Related software

Most agencies build ratings in commercial hydrometric data systems:
[AQUARIUS Time-Series](https://aquaticinformatics.com/) (Aquatic
Informatics), used by the Water Survey of Canada and the USGS, and
[WISKI](https://www.kisters.net/) and
[Hydstra](https://www.kisters.net/hydstra/) (KISTERS). They manage the
whole workflow, from gaugings to published discharge, but are
proprietary.

Open-source tools for fitting rating curves are mostly Bayesian:

| Software                                                                       | Language                            | Approach                                                                                          |
|--------------------------------------------------------------------------------|-------------------------------------|---------------------------------------------------------------------------------------------------|
| [BaRatin / BaRatinAGE](https://github.com/BaRatin-tools/BaRatinAGE) (INRAE)    | Fortran, with a graphical interface | Bayesian; priors from the hydraulic controls; multi-segment curves through a configuration matrix |
| [RBaM](https://CRAN.R-project.org/package=RBaM) (INRAE)                        | R                                   | R interface to BaM, the engine behind BaRatin                                                     |
| [bdrc](https://CRAN.R-project.org/package=bdrc)                                | R                                   | Bayesian hierarchical power law and generalized power law, with constant or varying scatter       |
| [ratingcurve](https://github.com/thodson-usgs/ratingcurve) (USGS, provisional) | Python                              | Bayesian segmented power law, with PyMC                                                           |

CSHShydRometry fits by least squares first of all, with no priors to
specify. Its limits come from the delta method or a bootstrap, and it
has explicit schemes for how the scatter changes with the flow. That
makes it quick to use, and a classical reference against which to
compare the Bayesian methods. It also runs the BaRatin method itself,
through RBaM, with the same interface as its other fits, so the two
approaches can be compared on the same gaugings. Beware that notation
differs between tools: BaRatin, for example, writes the power law as
$Q = a(h - b)^c$, swapping the roles of $b$ and $c$ used here. For a
comparison of methods for rating-curve uncertainty, see Kiang et
al. (2018), “A comparison of methods for streamflow uncertainty
estimation”, *Water Resources Research*,
[doi:10.1029/2018WR022708](https://doi.org/10.1029/2018WR022708).

## Citation

To cite CSHShydRometry in publications, please use the following (which
`citation("CSHShydRometry")` also prints):

Coia V, Moore RD, Whitfield P (2026). *CSHShydRometry: Statistical
Methods for Rating Curves*. R package version 0.0.1.9000,
<https://cshs-cwra.github.io/CSHShydRometry/>.

As BibTeX:

``` bibtex
@Manual{,
  title = {CSHShydRometry: Statistical Methods for Rating Curves},
  author = {Vincenzo Coia and R. Dan Moore and Paul Whitfield},
  year = {2026},
  note = {R package version 0.0.1.9000},
  url = {https://cshs-cwra.github.io/CSHShydRometry/},
}
```

## Acknowledgements

CSHShydRometry is a collaboration between two affiliated societies of
the Canadian Water Resources Association (CWRA): the [Canadian Society
for Hydrological Sciences
(CSHS)](https://cwra.org/en/affiliates-programs/cshs/) and the North
American Stream Hydrographers (NASH; Moore, Brzoza, and Whitfield,
2023). The CSHS is responsible for maintaining the package, and the
package’s name recognizes its support, following the
[CSHShydRology](https://cshs.cwra.org/en/hydrology/) package.

<p>
<img src="man/figures/logo-cshs.png" alt="CSHS logo" width="180">   
<img src="man/figures/logo-nash.png" alt="NASH logo" width="110">
</p>

Moore, R. D., Brzoza, D. R., and Whitfield, P. H. (2023). Introducing
the North American Stream Hydrographers (NASH). *Confluence: Journal of
Watershed Science and Management*, 6(1), 1–4.
<https://doi.org/10.22230/jwsm.2023v6n1a41>

## Contributing

Contributions are welcome; see [CONTRIBUTING.md](CONTRIBUTING.md).
Please note that this project is released with a [Contributor Code of
Conduct](CODE_OF_CONDUCT.md). By participating in this project you agree
to abide by its terms.
