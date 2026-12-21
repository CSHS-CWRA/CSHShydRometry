# CSHShydRometry (development version)

* First CRAN release.

* Fitting functions are named for the model they fit, such as `rc_powerlaw()`,
  `rc_powerlaw_log()` and `rc_2seg_powerlaw()`. Their arguments are `discharge`
  and `stage` (formerly `q` and `h`), and every argument after those must be
  named.

* How the gaugings scatter about the curve is chosen by a single `variance`
  argument taking a variance scheme.

* `c`, the offset, can be held at a known value with `offset` in
  `rc_powerlaw()` and `rc_powerlaw_log()`. `rc_log_ols()` is removed.

* `rc_2seg_powerlaw()` uses `combine = "replace"` or `"add"` to say how the
  segments combine above the breakpoint (formerly `config`, `"piecewise"`
  or `"compound"`), and tries several starting breakpoints and keeps the best
  fit.

* New dataset `thompson_full` has every field visit to the Thompson River
  station, 1994 to 2024. `thompson` gains an `approval` column marking the
  provisional gaugings, and its gauging on 2002-08-23 is now 634 m³/s, not
  635, as the Water Survey confirmed.

* `predict()` has `method = "boot"` for every kind of fit, not only
  two-segment curves: bootstrap confidence limits, prediction limits and
  `pred_sd`, with `B` resamples and an optional `seed`. For two-segment
  fits, bootstrap prediction limits now take the scatter of a gauging from
  the residual standard error, as the delta method does, so they are
  slightly wider than before.

* New `rating_table()` makes a table of stage and discharge from a fitted
  curve, by default from the lowest gauged stage to 20% above the highest.

* New `plot()` method draws the gaugings and the fitted curve, or with
  `what`, a type of residual against stage; confidence and prediction
  limits are drawn where asked for.

* New `qqnorm()` method plots a fit's scaled residuals against a normal
  distribution, to check the assumption behind its limits.

* `residuals()` gains `type = "percent"`: each gauging's departure from the
  curve as a percentage of the fitted discharge.

* `predict()` accepts missing stages: a `new_stage` that is `NA` gives a row
  of `NA`s, where asking for limits was an error for most fits. A daily stage record with
  gaps now gives a discharge series of the same length.

* `predict()` gains `pred_sd = TRUE`, which adds the prediction standard
  deviation as a column: the standard deviation of a new gauging about the
  fitted curve, which the prediction limits are built from.

* `vignette("uncertainty")` has a new section, "Checking new gaugings",
  which holds back the recent Thompson gaugings and checks them against a
  curve fitted to the earlier ones.

* `residuals()` and `plot()` take `new_stage` and `new_discharge`, to check
  gaugings the curve was not fitted to. `residuals()` gains
  `type = "percentile"`: where a gauging falls in the distribution the fit
  gives for it.

* New vignette, `vignette("screening")`, uses the field-visit record to
  question gaugings before fitting.

* Bug fixes: `rc_poly(degree = 1)` fitted spurious higher-order terms, and
  user-supplied weights fell out of step with the gaugings when any had a
  missing value.

# CSHShydRometry 0.0.1

* First packaged version, a prototype, not released. Derived from rating-curve
  functions written by R. Dan Moore.
