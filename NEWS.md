# CausalSpline 0.2.0

Results can differ from 0.1.0.

## Corrections

* `method = "dr"` averaged the IPW and G-computation curves 50/50 and was not
  doubly robust. It now regresses an augmented pseudo-outcome on the treatment
  spline (Kennedy et al., 2017).
* Standard errors for `method = "dr"` omitted the covariance of the two
  estimators and were too small. They now use the influence function.
* `gradient_curve()`, `fragility_curve()` and `region_fragility()` used the
  G-computation curve when the fit was doubly robust. They now use the fitted
  curve.
* `predict()` for G-computation and doubly robust fits set covariates to zero,
  so estimates and standard errors did not match the fitted curve. This also
  affected `fragility_norm`.
* The gamma and beta GPS weights used the wrong scale or dispersion.
* `df_gps` and `spline_type` were ignored in the GPS model. Continuous
  covariates now enter as splines. Use `df_gps = NULL` for linear terms.
* The bootstrap for IPW now refits the GPS model.
* `spline_type = "bs"` used two more degrees of freedom than requested.
* Missing covariates caused an error or misaligned rows; long formulas failed.
* The fragility plot shaded the gaps between separate high-fragility regions.
* `normalize` in `region_fragility()` had no effect. See the new `value`.

## New

* `gradient_curve()` returns standard errors for both derivatives.
* `fragility_curve()` returns two warning scores, `fragility_unc` and
  `fragility_support`, that increase with slope uncertainty and with sparse
  support. `fragility_norm` is kept but decreases with uncertainty.
* `fragility_curve()` accepts absolute `cutoffs`. The default zones are
  relative to each curve, which the documentation now states.
* The package tests now run in `R CMD check`.
