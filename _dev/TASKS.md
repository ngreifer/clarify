# TASKS

## To Do

- Store the subgroups defined by `by` as metadata on the output of `sim_adrf()` and `sim_ame()`, so other packages can recover them without parsing labels (noted 2026-12-03, for an `as_adrf()` method for `clarify_adrf` objects in *adrftools*).
  - At present the output keeps only the names of the `by` variables (`attr(out, "by")`). The subgroup values exist only in the column labels (e.g., `E[Y(0.58)|0,Black]`), where `.attach_pred_data_to_fit()` (`R/sim_ame.R`) has pasted them together with `","`. Splitting the labels back apart fails when a level contains a comma, and every value comes back as a string (`Male` becomes `"0"`, not `0`).
  - The subgroup order is the alphabetical order of the pasted strings, because `factor()` sorts them. It is not the order of the levels of each variable, so `"10"` comes before `"2"` and a factor's own level order is lost.
  - Proposed: keep the unique rows of the `by` model frame, in the order the subgroups appear in the output, as a data frame attribute (e.g., `attr(out, "by_grid")`). Each column should keep its original type, factor levels included. `sim_adrf()` should also store a per-column map to its subgroup row (or a `by_id` index), so a consumer can match each column of the draws to a subgroup without reading its name. Under `misim()`, check that the subgroups are the same in every imputed dataset.
  - Consider storing the response name and the family of the fitted model as well, which `as_adrf()` would otherwise need the user to supply.

## Done

- Replaced the custom simultaneous inference code in `summary.clarify_est()` and `confint.clarify_est()` with *simultaneous* (added to Imports), using `quantile_type = 8` to match the pointwise quantile intervals; fixed the backward calibration of simultaneous p-values and the error with `method = "wald"` p-values; added `tests/testthat/test-summary.R` (2026-12-03).
