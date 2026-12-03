# TASKS

## To Do

- Consider converting the per-model blocks in `tests/testthat/test-sim.R` and `tests/testthat/test-sim_ame.R` (24 near-identical copies, one per model class) to *patrick* cases with a per-case `skip_if_not_installed()` (noted 2026-12-03).
- Dead code found while measuring coverage (noted 2026-12-03): the `method = "optimal"` branches of `summary.clarify_est()` and `confint.clarify_est()` are unreachable because `match_arg()` allows only `"quantile"` and `"wald"`; `check_transform()` in `R/checks.R` is never called; the `"sim_ame"` and `"sim_setx"` branches of `print.clarify_est()` are shadowed by their own `print()` methods. Decide whether to remove them.

## Done

- Stored the subgroups defined by `by` on the output of `sim_ame()` and `sim_adrf()` as `attr(, "by_grid")` (unique rows of the `by` model frame, original types kept) and `attr(, "by_id")` (subgroup row for each estimate), for an `as_adrf()` method in *adrftools*. Subgroups are now ordered by each variable's own order rather than alphabetically by label; `by` variables with missing values are an error; `misim()` checks that the subgroups are the same in every imputation. `sim_adrf()` also stores `"response"`, `"family"`, and `"type"`. `[` subsets `"by_id"`; arithmetic across subgroups drops the subgroup attributes. `plot.clarify_adrf()` now uses `"by_id"` instead of parsing labels (2026-12-03).
- Removed *withr* from Suggests (dropped `tests/testthat/setup.R`, whose `options(width = 10000)` was overridden inside every `test_that()` by testthat's own reproducible-output settings); added *patrick* (2026-12-03).
- Added tests (`test-by.R`, `test-sim_adrf.R`, `test-sim_ame_contrast.R`, `test-sim_setx.R`, `test-plot.R`, `test-methods.R`); coverage went from 46% to 92%. Bugs found and fixed along the way: `contrast = "log(sr)"` rejected; `E[dY/d(NULL)]` names; `sim_setx()` failing without `x` and with ordered predictors; `sim_apply()` erroring instead of filling `NA` for empty results; `FUN` not checked for `coefs` with custom coefficients; `Ops` checking a nonexistent `"hash"` attribute; unnamed simulated coefficients when `vcov` had no names; missing `"by"` attribute after `misim()`; cryptic `cbind()` error (2026-12-03).
- Updated plotting code for *ggplot2* 4.0.0: data frames and `.data` pronouns instead of vectors in `aes()`, `dropped_aes` and *cli* conditions in `StatNormal` (2026-12-03).
- Replaced the custom simultaneous inference code in `summary.clarify_est()` and `confint.clarify_est()` with *simultaneous* (added to Imports), using `quantile_type = 8` to match the pointwise quantile intervals; fixed the backward calibration of simultaneous p-values and the error with `method = "wald"` p-values; added `tests/testthat/test-summary.R` (2026-12-03).
