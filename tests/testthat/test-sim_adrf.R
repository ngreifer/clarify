test_that("sim_adrf() computes the ADRF", {
  mdata <- readRDS(test_path("fixtures", "mdata.rds"))

  fit <- glm(binY ~ treat * age + educ + race + re74, data = mdata,
             family = binomial)

  set.seed(123)
  s <- sim(fit, n = 5)

  e <- sim_adrf(s, "age", n = 5, verbose = FALSE)

  expect_good_clarify_est(e)
  expect_s3_class(e, "clarify_adrf")
  expect_identical(ncol(e), 5L)
  expect_equal(attr(e, "at"), seq(min(mdata$age), max(mdata$age), length.out = 5))
  expect_identical(names(e), sprintf("E[Y(%s)]", attr(e, "at")))
  expect_identical(attr(e, "var"), "age")
  expect_identical(attr(e, "contrast"), "adrf")
  expect_identical(attr(e, "response"), "binY")
  expect_s3_class(attr(e, "family"), "family")
  expect_identical(attr(e, "family")$family, "binomial")
  expect_null(attr(e, "type"))

  # Estimates are average predictions setting `age` to each value
  for (i in seq_along(attr(e, "at"))) {
    nd <- mdata
    nd$age <- attr(e, "at")[i]
    expect_equal(unname(coef(e)[i]),
                 mean(predict(fit, newdata = nd, type = "response")))
  }

  # Supplied `at` is sorted
  e <- sim_adrf(s, "age", at = c(40, 20, 30), verbose = FALSE)
  expect_identical(attr(e, "at"), c(20, 30, 40))
  expect_identical(names(e), c("E[Y(20)]", "E[Y(30)]", "E[Y(40)]"))

  # `type` is stored
  e <- sim_adrf(s, "age", at = c(20, 30), type = "link", verbose = FALSE)
  expect_identical(attr(e, "type"), "link")

  nd <- mdata
  nd$age <- 20
  expect_equal(unname(coef(e)[1L]),
               mean(predict(fit, newdata = nd, type = "link")))

  # Subsetting
  e <- sim_adrf(s, "age", at = c(20, 30), subset = treat == 1, verbose = FALSE)

  nd <- mdata[mdata$treat == 1, ]
  nd$age <- 30
  expect_equal(unname(coef(e)[2L]),
               mean(predict(fit, newdata = nd, type = "response")))
})

test_that("sim_adrf() computes the AMEF", {
  mdata <- readRDS(test_path("fixtures", "mdata.rds"))

  fit <- lm(re78 ~ treat * poly(age, 2) + educ + race + re74, data = mdata)

  set.seed(123)
  s <- sim(fit, n = 5)

  e <- sim_adrf(s, "age", contrast = "amef", at = c(20, 30, 40),
                verbose = FALSE)

  expect_good_clarify_est(e)
  expect_identical(attr(e, "contrast"), "amef")
  expect_identical(names(e), sprintf("E[dY/d(age)|%s]", c(20, 30, 40)))
  expect_identical(attr(e, "family")$family, "gaussian")

  # The AMEF is the derivative of the ADRF
  h <- 1e-4
  e_lo <- sim_adrf(s, "age", at = c(20, 30, 40) - h, verbose = FALSE)
  e_hi <- sim_adrf(s, "age", at = c(20, 30, 40) + h, verbose = FALSE)

  expect_equal(unname(coef(e)),
               unname(coef(e_hi) - coef(e_lo)) / (2 * h),
               tolerance = 1e-5)

  e <- sim_adrf(s, "age", contrast = "amef", at = c(20, 30), by = ~treat,
                verbose = FALSE)
  expect_identical(names(e),
                   c("E[dY/d(age)|20,0]", "E[dY/d(age)|30,0]",
                     "E[dY/d(age)|20,1]", "E[dY/d(age)|30,1]"))

  expect_error(sim_adrf(s, "age", contrast = "amef", eps = -1, verbose = FALSE))
})

test_that("sim_adrf() checks its arguments", {
  mdata <- readRDS(test_path("fixtures", "mdata.rds"))

  fit <- lm(re78 ~ treat + age + educ + race, data = mdata)

  s <- sim(fit, n = 5)

  expect_error(sim_adrf(s, verbose = FALSE),
               "must be supplied")
  expect_error(sim_adrf(s, c("age", "educ"), verbose = FALSE),
               "name of the desired focal variable")
  expect_error(sim_adrf(s, "ageAAA", verbose = FALSE),
               "not present in the original model")
  expect_error(sim_adrf(s, "treat", verbose = FALSE),
               "numeric variable taking on more than two values")
  expect_error(sim_adrf(s, "race", verbose = FALSE),
               "numeric variable taking on more than two values")
  expect_error(sim_adrf(s, "age", contrast = "aaa", verbose = FALSE))
  expect_error(sim_adrf(s, "age", at = "a", verbose = FALSE))
  expect_error(sim_adrf(s, "age", n = 0, verbose = FALSE))
  expect_warning(sim_adrf(s, "age", at = c(100, 110), verbose = FALSE),
                 "outside the range")
  expect_warning(sim_adrf(s, "age", n = 3, outcome = "a", verbose = FALSE),
                 "ignored for univariate models")

  s0 <- sim(coefs = coef(fit), vcov = vcov(fit), n = 5)
  expect_error(sim_adrf(s0, "age", verbose = FALSE),
               "when\\s+a\\s+model\\s+fit\\s+was\\s+supplied")
})

test_that("sim_adrf() works with multi-category outcomes", {
  skip_if_not_installed("MASS")

  mdata <- readRDS(test_path("fixtures", "mdata.rds"))
  mdata$Y_ord <- cut(mdata$re78, c(-Inf, 0, 5000, Inf), ordered_result = TRUE)

  fit <- MASS::polr(Y_ord ~ treat + age + educ, data = mdata, Hess = TRUE)

  s <- sim(fit, n = 5)

  expect_error(sim_adrf(s, "age", n = 3, verbose = FALSE),
               "must be supplied with multivariate models")
  expect_error(sim_adrf(s, "age", n = 3, outcome = "AAA", verbose = FALSE),
               "nly the following values")

  e <- sim_adrf(s, "age", n = 3, outcome = levels(mdata$Y_ord)[3L],
                verbose = FALSE)
  expect_good_clarify_est(e)
  expect_identical(attr(e, "response"), "Y_ord")
})

test_that("sim_adrf() prints", {
  mdata <- readRDS(test_path("fixtures", "mdata.rds"))

  fit <- lm(re78 ~ treat + age + educ + race, data = mdata)

  set.seed(123)
  s <- sim(fit, n = 5)

  e <- sim_adrf(s, "age", n = 21, by = ~treat, verbose = FALSE)

  out <- capture.output(print(e))
  expect_match(out[1L], "sim_adrf")
  expect_match(out, "Average dose-response function of `age`", all = FALSE)
  expect_match(out, "within levels of `treat`", all = FALSE)
  expect_match(out, "42 quantities estimated", all = FALSE)
  expect_match(out, "rows omitted", all = FALSE)

  e <- sim_adrf(s, "age", at = c(20, 30), contrast = "amef", verbose = FALSE)

  out <- capture.output(print(e, max.ests = 10))
  expect_match(out, "Average marginal effect function of `age`", all = FALSE)
  expect_false(any(grepl("rows omitted", out)))
})

test_that("sim_adrf() gives the same results however the predictions are chunked", {
  skip_if_not_installed("patrick")

  mdata <- readRDS(test_path("fixtures", "mdata.rds"))

  fit <- glm(binY ~ treat * age + educ + race + re74, data = mdata,
             family = binomial)

  set.seed(123)
  s <- sim(fit, n = 5)

  at <- c(20, 25, 30, 35, 40)

  patrick::with_parameters_test_that(
    "contrast = {contrast}, by = {by_label}",
    {
      by <- if (by_label == "none") NULL else stats::reformulate(by_label)

      e_one <- sim_adrf(s, "age", at = at, contrast = contrast, by = by,
                        verbose = FALSE)

      # Room for exactly one or two copies of the data per prediction, and
      # less than one (each value of `at` is then predicted alone)
      for (max_rows in nrow(mdata) * c(2, 1, .5)) {
        rlang::local_options(clarify.max_rows = max_rows)

        e_chunked <- sim_adrf(s, "age", at = at, contrast = contrast, by = by,
                              verbose = FALSE)

        expect_equal(e_chunked, e_one, ignore_attr = "family")
      }
    },
    .cases = expand.grid(by_label = c("none", "race"),
                         contrast = c("adrf", "amef"),
                         stringsAsFactors = FALSE)
  )
})

test_that("chunks of `at` respect the row limit", {
  chunks <- clarify:::.chunk_at(n_at = 7, rows_per_at = 100, max_rows = 250)
  expect_identical(unname(chunks), list(1:2, 3:4, 5:6, 7L))

  chunks <- clarify:::.chunk_at(n_at = 3, rows_per_at = 1000, max_rows = 10)
  expect_identical(unname(chunks), list(1L, 2L, 3L))

  chunks <- clarify:::.chunk_at(n_at = 3, rows_per_at = 10, max_rows = 1e5)
  expect_identical(unname(chunks), list(1:3))

  mdata <- readRDS(test_path("fixtures", "mdata.rds"))
  s <- sim(lm(re78 ~ treat + age, data = mdata), n = 5)

  rlang::local_options(clarify.max_rows = "a")
  expect_error(sim_adrf(s, "age", n = 3, verbose = FALSE), "clarify.max_rows")
})
