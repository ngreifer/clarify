# Plan: move parallel processing from *pbapply* to *future* and *progressr*

Status: agreed in outline on 2026-12-04, not started. Read this whole file before changing anything, then follow the `/r-parallel` skill (`~/.config/agents/skills/r-parallel/SKILL.md`), which owns how parallelism and progress bars are implemented in these packages. Where this plan and the skill disagree on implementation details, the skill wins; this plan records the decisions about the user-facing transition, which the skill does not cover.

## Why

*clarify* parallelizes `sim_apply()` (and so `sim_ame()`, `sim_adrf()`, and `sim_setx()`, which call it) with `pbapply::pblapply()`, controlled by a `cl` argument, with a progress bar controlled by `verbose`. The house convention (the skill's contract) is that the *future* plan is the whole interface (no `cl`-type argument) and that progress is reported through *progressr*, signaled unconditionally and shown only when the user has set a handler (no `verbose` argument for it). Moving also drops *pbapply* from Imports; *future*, *future.apply*, and *progressr* go in Suggests.

Note on reproducibility: the simulated coefficients are drawn in `sim()` or `misim()`, before `sim_apply()` runs, so results do not depend on the backend or the number of workers unless a user's `FUN` itself draws random numbers. The skill's RNG-stream machinery still applies for that case, but the switch does not change existing results in general.

## Decisions already made

The transition is staged over two releases so that existing scripts keep working.

**Release 1 (the next release after the switch):**

- `cl` is deprecated but still honored. When it is supplied, `sim_apply()` sets a temporary plan for the duration of the call and restores the user's plan on exit:
  - an integer `n`: `future::plan("multicore", workers = n)` on Unix-alikes (this matches what *pbapply* does now, forking with `parallel::mclapply()`), and on Windows, where *pbapply* currently ignores integer `cl`, run sequentially as now;
  - a cluster object from `parallel::makeCluster()`: `future::plan("cluster", workers = cl)`.
  - It gives a deprecation warning that shows the exact replacement code for what was supplied, e.g., `` Use `future::plan("multicore", workers = 4)` before calling `sim_apply()` instead. ``
- `verbose` left at its default (`interactive()`): no warning. Give a once-per-session message (not a warning, because the user did nothing wrong) when the progress bar would have been shown, i.e., in interactive sessions, saying that progress bars now use *progressr* and how to turn them on: `progressr::handlers(global = TRUE)`. `rlang::inform(..., .frequency = "once", .frequency_id = "clarify_progressr")` does this.
- `verbose = TRUE` supplied explicitly: a deprecation warning pointing to `progressr::handlers(global = TRUE)`.
- `verbose = FALSE` supplied explicitly: accepted silently. It is common in scripts and tests and does no harm.
- Do not call `progressr::with_progress()` inside the package to keep showing the bar by default; the skill's contract (and *progressr*'s own guidance) leaves showing progress to the user.

**Release 2:** `cl` becomes defunct (an error with the same replacement code). `verbose` is removed or becomes defunct, depending on what remains of its second role (next section).

## The second job of `verbose`

`verbose` also controls the warning in `sim_apply()` when `FUN` is not supplied ("`FUN` not supplied; returning simulated coefficients"); the documentation says to "Set `FUN` to `NULL` or `verbose` to `FALSE` to suppress this warning." Before deprecating `verbose`, decide what replaces that: the simplest is to rely on `FUN = NULL`, which already suppresses the warning, and update the documentation to say only that. Ask the user if unsure.

## Where the code and documentation are

Checked on 2026-12-04; re-check with `rg -n "\bcl\b|pbapply|verbose" R/ vignettes/ README.Rmd DESCRIPTION`.

- `R/sim_apply.R`: `sim_apply()` has `verbose = interactive()` and `cl = NULL`; it sets `pbapply::pboptions(type = if (verbose) "timer" else "none")` and calls `pbapply::pblapply(..., cl = cl)` in two places (the `misim()` branch and the single-fit branch). The `@param verbose` and `@param cl` documentation is here and is inherited by the wrappers.
- `R/sim_ame.R`, `R/sim_adrf.R`, `R/sim_setx.R`: each wrapper has `verbose = interactive()` and `cl = NULL` and passes both to `sim_apply()`. They also validate `verbose` with `arg::arg_flag()`. (Calls such as `insight::get_predictors(..., verbose = FALSE)` are unrelated.)
- `FUN` objects passed to the workers: `sim_ame()` and `sim_adrf()` build theirs with `.make_avg_pred_fun()` (in `R/sim_ame.R`), which already avoids carrying the wrapper's environment, so the workers do not receive all the simulations. `sim_setx()` still defines its `FUN` inline and does carry its environment; check what reaches the workers per the skill's guidance.
- `vignettes/clarify.Rmd`: the argument lists for `sim_apply()`, `sim_setx()`, `sim_ame()`, and `sim_adrf()` each describe `verbose` ("whether to display a progress bar") and `cl` (number of cores or a cluster object); there are four of each. The section near line 191 discusses speed. `README.Rmd` mentions parallel processing in one sentence near the end.
- `DESCRIPTION`: `pbapply (>= 1.7-4)` in Imports.

## Steps

1. Follow the skill's workflow: survey `sim_apply()`'s loop as its candidate (time one unit on realistic input, estimate the gain, report), and confirm with the user before implementing.
2. Implement per the skill (copy its `assets/parallel.R` helpers, replace the two `pblapply()` calls with its parallel lapply, wire *progressr* per `references/progress.md`).
3. Add the release-1 handling of `cl` and `verbose` described above. Test that an integer `cl` and a cluster object each give the deprecation warning and the same results as the sequential run, that the user's plan is restored afterward (including after an error), that the once-per-session message appears once, and that `verbose = TRUE` warns.
4. Add the skill's "Parallelization with *future*" `@details` section to `sim_apply()` and the wrappers, update the `cl` and `verbose` `@param` entries to say they are deprecated and what to use instead, and update the vignette's argument lists and the README sentence. Load the `/r-doc-style` skill first.
5. NEWS: one bolded item for the change in interface (deprecation of `cl` and the progress bar), with the replacement code; one item for the dependency change.
6. Update `_dev/TASKS.md` and the audit note (`_dev/audit-2026-12-03.md`, proposal 7).
