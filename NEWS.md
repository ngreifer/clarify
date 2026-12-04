clarify News and Updates
======

# *clarify* (development version)

* When `by` is supplied to `sim_ame()` or `sim_adrf()`, the output now contains the attributes `"by_grid"`, a data frame of the subgroups with each variable keeping its original type, and `"by_id"`, which identifies the subgroup of each estimate. This makes it possible to identify the subgroups without parsing the names of the estimates (e.g., for use in *adrftools*).

* The output of `sim_adrf()` now contains the attributes `"response"`, `"family"`, and `"type"`.

* **In `sim_setx()`, a single prediction is now named by the values of the set predictors** (e.g., `"treat = 1"`) rather than `"1"`.

* **Subsetting the output of `sim_setx()` with `[` now returns a plain `<clarify_est>` object unless all estimates are kept.** Previously, the subset kept the `<clarify_setx>` class with a reference grid that no longer matched the estimates, which made `plot()` fail after subsetting first differences.

* `sim_adrf()` is faster, by up to 10 times with `by`. Predictions are now made for several values of `at` at once and for all subgroups together; to limit memory use, at most `getOption("clarify.max_rows", 1e5)` rows are predicted at once. `sim_ame()` now uses the same limit; previously, it predicted all combinations of the values in `var` at once.

* **The subgroups defined by `by` in `sim_ame()` and `sim_adrf()` are now ordered by the levels of each variable** (e.g., in the order of a factor's levels or a numeric variable's values). Previously, they were ordered alphabetically by their labels, so `"10"` came before `"2"`. Variables in `by` can no longer contain missing values.

* Fixed a bug in which the `"by"` attribute was missing from the output of `sim_ame()` and `sim_adrf()` after `misim()`. An error is now thrown when the subgroups defined by `by` differ across imputed datasets.

* Fixed a bug in `sim_ame()` in which `contrast = "log(sr)"` was not allowed, despite being documented.

* Fixed a bug in `sim_ame()` in which average marginal effects were named `E[dY/d(NULL)]` when `var` was supplied as a list, e.g., `list(x = NULL)`.

* Fixed a bug in `sim_setx()` in which an error was thrown when `x` was not supplied or when the model contained an ordered factor predictor.

* Fixed a bug in `sim_apply()` in which an error was thrown when `FUN` returned no estimates for some simulations, rather than replacing them with `NA`.

* `sim_apply()` now requires `FUN` to accept a `coefs` argument when the coefficients were supplied directly to `sim()` or `misim()`, as documented.

* Fixed a bug in which arithmetic on `<clarify_est>` objects produced from different calls to `sim()` did not throw an error.

* Fixed a bug in `sim()` in which the simulated coefficients were unnamed when `coefs` was named but `vcov` was not.

* Fixed a bug in which arithmetic between a `<clarify_est>` object and a vector with one value per estimate (e.g., `est - c(0, 1)`) applied the values to the wrong simulated draws. Vectors of any other length besides 1 now yield an error.

* Fixed a bug in `sim_ame()` and `sim_adrf()` after `misim()` in which `subset` could not refer to objects defined in the calling function.

* **`NA` values among the simulated estimates are now treated conservatively in `summary()`, `confint()`, and `plot()`.** With `method = "quantile"`, the draws with `NA` values are treated as if they fell outside the confidence intervals, and each is counted as more extreme than the null value in computing p-values; when there are too many for this to be possible, the bounds are infinite. Previously, these draws were dropped, which could make the intervals too narrow because the draws that fail are usually extreme ones. With `method = "wald"`, `NA` or infinite values now yield an error. The warnings when `NA` values are produced now give the number of draws affected. See the new section on missing values in `?summary.clarify_est`.

* Fixed a bug in `summary()` with `method = "quantile"` in which p-values could exceed 1 when many simulated estimates were equal to the null value.

* `sim_ame()` now warns when `contrast` is supplied but only one average adjusted prediction is requested; previously, `contrast` was silently ignored.

* `sim()` and `misim()` now throw an informative error when the degrees of freedom supplied in `dist` are not positive, and when `vcov` is supplied as a string or function and the resulting covariance matrix does not match the coefficients.

* Fixed a bug in `sim_setx()` when `x` contained identical rows.

* `plot.clarify_adrf()` now passes `...` to `ggplot2::geom_line()` (e.g., to set `linewidth`); previously, `...` was ignored.

* Documentation fixes, including the format of `dist` in `misim()`, the name of the `"sim_hash"` attribute, and the default extraction of coefficients and covariance matrices in `sim()` and `misim()`.

* Plots have been updated for *ggplot2* 4.0.0, which is now required. In `plot.clarify_adrf()`, the confidence bands are now drawn beneath the lines.

* Fixed a bug in `summary()` with `simultaneous = TRUE` in which the simultaneous p-values were calibrated in the wrong direction, making them smaller than the pointwise p-values instead of larger, and in which requesting p-values with `method = "wald"` yielded an error.

* Simultaneous confidence intervals and p-values are now computed using code from the [*simultaneous*](https://github.com/ngreifer/simultaneous) package, which is included in *clarify* until *simultaneous* is available on CRAN. The calibrated level for quantile intervals is now computed exactly rather than by a numerical search, and the critical value for Wald intervals is computed more precisely, so results may differ slightly from those of previous versions. Simulations that yield `NA` or infinite values no longer cause an error.

# *clarify* 0.2.3

* Fixed a bug in the parameterization of the multivariate t-distribution. Thanks to Christopher Johnston for pointing it out. Unfortunately this means all results produced by prior versions will not be perfectly reproducible when using this and future versions.

* Removed *chk* as a dependency; error messages now use *arg*.

* `verbose` is now set to `FALSE` by default when not in an interactive sessions.

* Documentation updates.

# *clarify* 0.2.2

* Simultaneous confidence bands and p-values are now available by setting `simultaneous = TRUE` in calls to `summary()` or `plot()`.

* `sim_setx()`, `sim_ame()`, and `sim_adrf()` now accept other arguments passed through `...`, which are passed to `marginaleffects::get_predict()` to compute predictions.

* Fixed a bug when using `sim_ame()` after `misim()` with `by` specified. Thanks to Arvind Ilamaran for pointing out this bug.

* Added references to the published article in *The R Journal*, including in the package citation (`citation("clarify")`).

* Fixed an issue where sampling from a t-distribution used a slightly incorrect covariance matrix, leading to intervals that could be a tiny bit too wide in small samples.

* Now using a new random number generator that is more tolerant of nearly singular covariance matrices. The removes a dependence on `mvnfast`. Results from prior versions of *clarify* will not be reproducible using this and future versions, even when using the same seed.

* Documentation updates.

* Error and warning messages are wrapped more nicely.

# *clarify* 0.2.1

* In `sim_ame()` and `sim_adrf()`, unit-level weights are no longer used to compute means, consistent with advice in [Gabriel et al. (2023)](https://doi.org/10.1002/sim.9969). For those using these functions after matching or weighting for the ATT or ATC, this will not change results. For matching or weighting for the ATE, this improves robustness against misspecified weights.

* In `sim_ame()`, more than one variable can be supplied to `var` to generate average adjusted predictions or compute average marginal effects with other variables set to supplied values. The help page for `sim_ame()` has been retooled to reflect this.

* In `transform()`, values can now be indicated by positional shortcuts of the form `.b{#}`, e.g., `.b1 - .b2`, to facilitate specifying transformations of the desired quantities without using the names of the quantities, which can be frustrating to use.

* When `reference = TRUE` with `plot()`, a blue line at the median of the simulated estimates is also included on the plot; when this value does not align with the estimate, quantile confidence intervals may be invalid.

# *clarify* 0.2.0

* `sim_ame()` and `sim_adrf()` now have a `by` argument, which can be used to estimate quantities of interest within subsets of one or more variables.

* `sim_setx()` can now receive a data frame for its `x` and `x1` arguments.

* `sim_ame()` can accept new options for `contrast`: `"sr"` for the survival ratio and `"srr"` for the switch relative risk.

* Slight speed improvements in `sim_ame()` with continuous `var` and `sim_adrf()` with `contrast = "amef"`.

* Typo fixes in vignettes.

# *clarify* 0.1.3

* Documentation updates incorporating the work of Rainey (2023). *clarify* already implemented the recommendations in Rainey (2023) so no functionality has changed.

# *clarify* 0.1.2

* Added the argument `reference` to `plot.clarify_est()`, which adds a reference normal distribution to the density of the estimates.

* Fixed error in `sim()` documentation about how degrees of freedom are computed. Thanks to @wviechtb. (#8)

* Fixed a warning that can occur about recovering model data, from `insight`.

# *clarify* 0.1.1

* In `summary.clarify_est()`, `null` can now be supplied as a named vector to specify the quantities for which p-values should be computed.

* Fixes in anticipation of breaking changes from `marginaleffects` to ensure compatibility (including with older versions).

* Updates to the README and vignettes.

# *clarify* 0.1.0

* First release!
