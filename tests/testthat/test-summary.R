test_that("simultaneous quantile intervals and p-values agree with each other", {
  mdata <- readRDS(test_path("fixtures", "mdata.rds"))

  fit <- glm(I(re78 > 0) ~ treat * age + educ + race + re74, data = mdata,
             family = binomial)

  set.seed(1234)
  s <- sim(fit, n = 500)

  e <- sim_adrf(s, var = "age", contrast = "adrf", at = seq(20, 40, by = 5),
                verbose = FALSE)

  draws <- unclass(drop_sim_class(e))

  ci_p <- confint(e)
  ci_s <- confint(e, simultaneous = TRUE)

  expect_equal(unname(ci_s),
               unname(simultaneous::simultaneous_ci(draws = draws,
                                                    quantile_type = 8)),
               ignore_attr = TRUE)

  # Simultaneous intervals are never narrower than pointwise ones (with slack
  # for the calibrated level being widened by a few ulps)
  expect_true(all(ci_s[, 1L] <= ci_p[, 1L] + 1e-10))
  expect_true(all(ci_s[, 2L] >= ci_p[, 2L] - 1e-10))

  # Nulls between draws, so none lands on an interval endpoint
  null <- apply(draws, 2L, quantile, probs = .04, type = 8) + 1e-9

  p_p <- summary(e, null = null)[, "P-value"]
  p_s <- summary(e, null = null, simultaneous = TRUE)[, "P-value"]

  expect_true(all(p_s >= p_p))

  # The simultaneous p-values invert the simultaneous intervals
  for (alpha in c(.05, .1, .2)) {
    ci <- confint(e, level = 1 - alpha, simultaneous = TRUE)

    expect_identical(unname(p_s <= alpha),
                     unname(null < ci[, 1L] | null > ci[, 2L]))
  }
})

test_that("simultaneous Wald intervals and p-values are wider and larger than pointwise ones", {
  mdata <- readRDS(test_path("fixtures", "mdata.rds"))

  fit <- glm(I(re78 > 0) ~ treat * age + educ + race + re74, data = mdata,
             family = binomial)

  set.seed(1234)
  s <- sim(fit, n = 500)

  e <- sim_ame(s, var = "treat", verbose = FALSE)
  e <- transform(e, RD = `E[Y(1)]` - `E[Y(0)]`)

  ci_p <- confint(e, method = "wald")
  ci_s <- confint(e, method = "wald", simultaneous = TRUE)

  expect_true(all(ci_s[, 2L] - ci_s[, 1L] > ci_p[, 2L] - ci_p[, 1L]))

  null <- c(.7, .7, 0)

  p_p <- summary(e, method = "wald", null = null)[, "P-value"]
  p_s <- summary(e, method = "wald", null = null,
                 simultaneous = TRUE)[, "P-value"]

  expect_true(all(p_s >= p_p))
  expect_true(all(p_s <= pmin(1, 3 * p_p)))
})

test_that("simultaneous inference drops simulations with NA values", {
  mdata <- readRDS(test_path("fixtures", "mdata.rds"))

  fit <- glm(I(re78 > 0) ~ treat * age + educ + race + re74, data = mdata,
             family = binomial)

  set.seed(1234)
  s <- sim(fit, n = 200)

  e <- sim_ame(s, var = "treat", verbose = FALSE)

  na_rows <- 1:5

  e_na <- unclass(e)
  is.na(e_na[na_rows, 2L]) <- TRUE
  class(e_na) <- class(e)

  draws <- unclass(drop_sim_class(e))[-na_rows, , drop = FALSE]

  expect_warning({
    ci <- confint(e_na, simultaneous = TRUE)
  }, "values are present among the estimates")

  expect_equal(unname(ci),
               unname(simultaneous::simultaneous_ci(draws = draws,
                                                    quantile_type = 8)),
               ignore_attr = TRUE)
})
