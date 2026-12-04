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

test_that("inference treats NA draws as falling outside the intervals", {
  mdata <- readRDS(test_path("fixtures", "mdata.rds"))

  fit <- glm(I(re78 > 0) ~ treat * age + educ + race + re74, data = mdata,
             family = binomial)

  set.seed(1234)
  s <- sim(fit, n = 200)

  e <- sim_ame(s, var = "treat", verbose = FALSE)

  # Without NA draws, intervals are the usual quantiles
  expect_equal(unname(confint(e)),
               unname(t(apply(as.matrix(e), 2L, quantile, probs = c(.025, .975),
                              type = 8))))

  na_rows <- 1:5
  prop_na <- length(na_rows) / nrow(e)

  e_na <- unclass(e)
  is.na(e_na[na_rows, 2L]) <- TRUE
  class(e_na) <- class(e)

  draws <- unclass(drop_sim_class(e))[-na_rows, , drop = FALSE]

  # Pointwise: the other draws at a level that covers .95 of all draws
  expect_warning({
    ci <- confint(e_na)
  }, "5\\s+of\\s+200\\s+simulated\\s+draws")

  a <- (1 - .95 / (1 - prop_na)) / 2
  expect_equal(unname(ci[2L, ]),
               quantile(draws[, 2L], probs = c(a, 1 - a), type = 8, names = FALSE))
  expect_equal(unname(ci[1L, ]), unname(confint(e)[1L, ]))

  # P-values: each NA draw counts as more extreme than the null value
  null <- coef(e)[[2L]]
  sm <- suppressWarnings(summary(e_na, null = c(NA, null)))
  p_ok <- 2 * min(sum(draws[, 2L] <= null), sum(draws[, 2L] >= null)) / nrow(draws)
  expect_equal(unname(sm[2L, "P-value"]), p_ok + prop_na * (1 - p_ok))

  # Simultaneous: calibrated on the complete draws at the higher level
  expect_warning({
    ci_s <- confint(e_na, simultaneous = TRUE)
  }, "values are present")

  expect_equal(unname(ci_s),
               unname(simultaneous::simultaneous_ci(draws = draws,
                                                    conf_level = .95 / (1 - prop_na),
                                                    quantile_type = 8)),
               ignore_attr = TRUE)

  expect_true(all(ci_s[, 1L] <= ci[, 1L] & ci_s[, 2L] >= ci[, 2L]))

  # Draws with infinite values are outside every band; no error or NA warning
  e_inf <- unclass(e)
  e_inf[na_rows, 2L] <- Inf
  class(e_inf) <- class(e)

  expect_no_warning(ci_inf <- confint(e_inf, simultaneous = TRUE))
  expect_equal(unname(ci_inf), unname(ci_s), ignore_attr = TRUE)

  # Too many NA draws give infinite bounds
  e_many <- unclass(e)
  is.na(e_many[1:20, 2L]) <- TRUE
  class(e_many) <- class(e)

  ci_many <- suppressWarnings(confint(e_many))
  expect_identical(unname(ci_many[2L, ]), c(-Inf, Inf))
  expect_true(all(is.finite(ci_many[1L, ])))

  ci_many_s <- suppressWarnings(confint(e_many, simultaneous = TRUE))
  expect_true(all(is.infinite(ci_many_s)))
})
