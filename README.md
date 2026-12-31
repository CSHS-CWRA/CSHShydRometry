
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
rating curves, checks them, tabulates them, and puts limits on the
discharge they give. It is written for hydrometric practitioners, and
needs no more statistics than its vignettes explain.

## Installation

The package is not on CRAN yet. Get it from GitHub:

``` r
remotes::install_github("CSHS-CWRA/CSHShydRometry")
```

## A first rating curve

Gaugings go in as a data frame with a row for each, read from your own
file:

``` r
gaugings <- read.csv("my-gaugings.csv")
```

The package comes with 93 gaugings from the Thompson River (Water Survey
of Canada station 08LF051), with `stage` in metres and `discharge` in
cubic metres per second. A rating curve describes a river while its
channel stays the same, and this one has shifted over the years, so the
curve here is fitted to the gaugings of the latest stable period.
(`vignette("data-only")` shows how to find it.)

``` r
library(CSHShydRometry)
recent <- subset(thompson, date >= as.Date("2023-01-01"))
fit <- rc_powerlaw(discharge, stage, data = recent)
fit
#> Call:
#> rc_powerlaw(discharge, stage, data = recent)
#> 
#> Curve: discharge = a (stage - c)^b
#>   Estimate Std. Error
#> a    54.61      4.436
#> b    1.875    0.03608
#> c   -1.287    0.06099
#> 
#> Scatter: standard deviation of a gauging = scale * discharge
#>       Estimate
#> scale  0.01304
#> 
#> 11 gaugings depart from the curve by 1.1% (root mean square).
```

The classic rating curve is a power law, $Q = a (h - c)^b$, relating
discharge $Q$ to stage $h$, where $c$ is the offset: the stage at which
the flow would stop. `rc_powerlaw()` fits it by least squares, taking
the gaugings to scatter in proportion to the flow. Printing the fit
shows the curve it estimated, how the gaugings scatter about it, and how
far they depart from it.

`plot()` draws the curve over the gaugings, with stage on the vertical
axis, as rating curves are drawn. Ask for a confidence level to add
limits for the curve itself, and a prediction level to add limits for a
new gauging:

``` r
plot(fit, conflev = 0.95, predlev = 0.95)
```

<img src="man/figures/README-curve-1.png" alt="" width="100%" />

`plot(fit, what = "percent")`, `qqnorm(fit)` and `plot_time(fit)` draw
the checks of a fit, each with a line on what to look for.

## Using the curve

`rating_table()` tabulates the curve, and marks the stages that lie
beyond the gaugings:

``` r
rating_table(fit)
#> # A tibble: 735 × 3
#>    stage discharge extrapolated
#>    <dbl>     <dbl> <lgl>       
#>  1  0.37      141. TRUE        
#>  2  0.38      142. FALSE       
#>  3  0.39      144. FALSE       
#>  4  0.4       146. FALSE       
#>  5  0.41      147. FALSE       
#>  6  0.42      149. FALSE       
#>  7  0.43      151. FALSE       
#>  8  0.44      152. FALSE       
#>  9  0.45      154. FALSE       
#> 10  0.46      156. FALSE       
#> # ℹ 725 more rows
```

`predict()` gives the discharge at any stages, with limits if you ask
for them:

``` r
predict(fit, c(1, 3, 6), conflev = 0.95, predlev = 0.95)
#> # A tibble: 3 × 7
#>   stage   fit ci_lwr ci_upr pi_lwr pi_upr extrapolated
#>   <dbl> <dbl>  <dbl>  <dbl>  <dbl>  <dbl> <lgl>       
#> 1     1  258.   255.   261.   249.   266. FALSE       
#> 2     3  837.   827.   847.   810.   864. FALSE       
#> 3     6 2263.  2215.  2312.  2180.  2347. FALSE
```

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
fit_poly <- rc_poly(discharge, stage, data = recent)
predict(fit, 3, conflev = 0.95)
#> # A tibble: 1 × 5
#>   stage   fit ci_lwr ci_upr extrapolated
#>   <dbl> <dbl>  <dbl>  <dbl> <lgl>       
#> 1     3  837.   827.   847. FALSE
predict(fit_poly, 3, conflev = 0.95)
#> # A tibble: 1 × 5
#>   stage   fit ci_lwr ci_upr extrapolated
#>   <dbl> <dbl>  <dbl>  <dbl> <lgl>       
#> 1     3  834.   824.   843. FALSE
```

## Two-segment curves

Where the river’s control changes, say when the water rises out of the
channel onto a floodplain, one power law is not enough. `rc_powerlaw2()`
fits two power laws that meet at a breakpoint stage, estimated along
with them. The Ardèche at Sauze, from the RBaM package, is such a river;
each of its gaugings comes with a reported standard uncertainty, which
goes in as `measurement_sd`:

``` r
sauze <- sauze()
fit2 <- rc_powerlaw2(
  discharge,
  stage,
  data = sauze,
  measurement_sd = uncertainty_sd
)
plot(fit2)
abline(h = coef(fit2)[["k"]], lty = 3)
```

<img src="man/figures/README-twoseg-1.png" alt="" width="100%" />

The dotted line marks the estimated breakpoint. The curve has a corner
there, so for limits near it, use
`predict(fit2, conflev = 0.95, method = "boot")`: the default delta
method is fast, but unreliable at the corner.

## Gaugings with known uncertainty

The Sauze fit above takes the reported uncertainties at their word. Its
variance scheme, `var_prop()` by default, describes only the scatter
they do not account for, which is estimated:

``` r
fit2
#> Call:
#> rc_powerlaw2(discharge, stage, data = sauze, measurement_sd = uncertainty_sd)
#> 
#> Curve: discharge = a1 (stage - c1)^b1 below the breakpoint k, and
#>   a2 (stage - c2)^b2 above it
#>    Estimate Std. Error
#> a1    44.06      3.643
#> b1    1.726     0.1299
#> c1  -0.4520    0.04299
#> a2    323.4           
#> b2    1.121     0.2107
#> c2    1.096     0.3325
#> k     1.610           
#> 
#> Scatter: each gauging's measurement_sd, and beyond it a
#>   standard deviation = scale * discharge
#>       Estimate
#> scale  0.05733
#> 
#> 38 gaugings depart from the curve by 7.7% (root mean square).
```

The prediction limits of such a fit are for the river’s true discharge.
For the limits a new gauging should fall within, give the gauging’s own
uncertainty as well:

``` r
predict(fit2, c(1, 3), predlev = 0.95)
#> # A tibble: 2 × 5
#>   stage   fit pi_lwr pi_upr extrapolated
#>   <dbl> <dbl>  <dbl>  <dbl> <lgl>       
#> 1     1  83.8   73.2   94.5 FALSE       
#> 2     3 666.   574.   758.  FALSE
predict(fit2, c(1, 3), predlev = 0.95, new_measurement_sd = c(5, 20))
#> # A tibble: 2 × 5
#>   stage   fit pi_lwr pi_upr extrapolated
#>   <dbl> <dbl>  <dbl>  <dbl> <lgl>       
#> 1     1  83.8   69.1   98.6 FALSE       
#> 2     3 666.   565.   766.  FALSE
```

## Bayesian fits

`rc_powerlaw_bayes()` and `rc_powerlaw2_bayes()` fit the same curves by
Bayesian inference, following the BaRatin method: what you know of the
river’s hydraulic controls goes in as priors. That helps most where
gaugings are few or the curve must reach beyond them. The sampling is
done by BaM, a separate program: install the RBaM package, then run
`install_bam()` once. Neither is needed for the other fits.

Three gaugings are too few for least squares to fit a power law. With
ranges for where the flow stops, the coefficient and the exponent, which
`vignette("bayesian")` works out from the channel, a Bayesian fit can:

``` r
set.seed(1)
channel <- control_generic(
  activation = elicit(-2, -0.5, family = "normal"),
  coefficient = elicit(40, 90, family = "lognormal"),
  exponent = elicit(1.6, 2.2, family = "normal")
)
fit_bayes <- rc_powerlaw_bayes(
  discharge,
  stage,
  data = recent[1:3, ],
  control = channel
)
predict(fit_bayes, c(1, 3, 6), conflev = 0.95)
#> # A tibble: 3 × 5
#>   stage   fit ci_lwr ci_upr extrapolated
#>   <dbl> <dbl>  <dbl>  <dbl> <lgl>       
#> 1     1  261.   176.   310. FALSE       
#> 2     3  850.   577.  1039. FALSE       
#> 3     6 2272.  1499.  3107. FALSE
```

The limits are wide, as they should be on three gaugings, and they
narrow as gaugings are added.

## Learn more

The [package website](https://cshs-cwra.github.io/CSHShydRometry/) has
the full reference and the vignettes:

- `vignette("data-only")`: a rating curve from start to finish, using
  gaugings alone: finding a stable period, fitting, checking, and making
  a rating table. Start here.
- `vignette("bayesian")`: the same analysis with what is known of the
  hydraulic control brought in, as priors.
- `vignette("uncertainty")`: confidence and prediction limits, what they
  assume, where they mislead, and checking new gaugings against a curve.
- `vignette("screening")`: using the field-visit record to question
  gaugings before fitting.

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
[Hydstra](https://www.kisters.net/product/hydrographic-software/)
(KISTERS). They manage the whole workflow, from gaugings to published
discharge, but are proprietary.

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

    #> Warning in citation("CSHShydRometry"): could not determine year for
    #> 'CSHShydRometry' from package DESCRIPTION file

Coia V, Moore RD, Whitfield P (????). *CSHShydRometry: Statistical
Methods for Rating Curves*. R package version 0.0.1.9000,
<https://cshs-cwra.github.io/CSHShydRometry/>.

As BibTeX:

``` bibtex
@Manual{,
  title = {CSHShydRometry: Statistical Methods for Rating Curves},
  author = {Vincenzo Coia and R. Dan Moore and Paul Whitfield},
  note = {R package version 0.0.1.9000},
  url = {https://cshs-cwra.github.io/CSHShydRometry/},
}
```

## Acknowledgements

CSHShydRometry is a collaboration between two affiliated societies of
the Canadian Water Resources Association (CWRA): the [Canadian Society
for Hydrological Sciences (CSHS)](https://cshs.cwra.org/en/) and the
North American Stream Hydrographers (NASH; Moore, Brzoza, and Whitfield,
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
<https://doi.org/10.22230/jwsm.2023v16n1a41>

## Contributing

Contributions are welcome; see
[CONTRIBUTING.md](https://github.com/CSHS-CWRA/CSHShydRometry/blob/main/CONTRIBUTING.md).
Please note that this project is released with a [Contributor Code of
Conduct](https://github.com/CSHS-CWRA/CSHShydRometry/blob/main/CODE_OF_CONDUCT.md).
By participating in this project you agree to abide by its terms.
