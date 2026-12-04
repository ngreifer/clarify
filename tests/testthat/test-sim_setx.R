test_that("sim_setx() computes predictions at typical values", {
  mdata <- readRDS(test_path("fixtures", "mdata.rds"))
  mdata$race_o <- factor(mdata$race, ordered = TRUE)

  fit <- glm(binY ~ treat + age + educ + race_o + married + re74,
             data = mdata, family = binomial)

  set.seed(123)
  s <- sim(fit, n = 5)

  e <- sim_setx(s, verbose = FALSE)

  expect_good_clarify_est(e)
  expect_s3_class(e, "clarify_setx")
  expect_identical(names(e), "Typical")
  expect_false(attr(e, "fd"))

  # Typical values: mode for binary variables, mean for other numeric
  # variables, median for ordered factors
  setx <- attr(e, "setx")
  expect_identical(setx$treat, 0L)
  expect_identical(setx$married, 0L)
  expect_equal(setx$age, mean(mdata$age))
  expect_equal(setx$race_o, sort(mdata$race_o)[ceiling(nrow(mdata) / 2)])

  expect_equal(unname(coef(e)),
               unname(predict(fit, newdata = setx, type = "response")))

  out <- capture.output(print(e))
  expect_match(out[1L], "sim_setx")
  expect_match(out, "All predictors set at typical values", all = FALSE)
})

test_that("sim_setx() computes predictions over a grid", {
  mdata <- readRDS(test_path("fixtures", "mdata.rds"))

  fit <- lm(re78 ~ treat * age + educ + race + re74, data = mdata)

  set.seed(123)
  s <- sim(fit, n = 5)

  e <- sim_setx(s, x = list(treat = 0:1, race = c("black", "white")),
                verbose = FALSE)

  expect_good_clarify_est(e)
  expect_identical(ncol(e), 4L)
  expect_identical(names(e),
                   c("treat = 0, race = \"black\"", "treat = 1, race = \"black\"",
                     "treat = 0, race = \"white\"", "treat = 1, race = \"white\""))

  setx <- attr(e, "setx")
  expect_identical(attr(setx, "set_preds"), c("treat", "race"))
  expect_equal(unname(coef(e)), unname(predict(fit, newdata = setx)))

  out <- capture.output(print(e))
  expect_match(out, "Predictors set: `treat` and `race`", all = FALSE)
  expect_match(out, "All others set at typical values", all = FALSE)

  # A data frame gives the grid directly
  e2 <- sim_setx(s, x = data.frame(treat = c(0, 1), age = c(20, 40)),
                 verbose = FALSE)
  expect_identical(names(e2), c("treat = 0, age = 20", "treat = 1, age = 40"))

  # Identical rows get unique labels
  e_dup <- sim_setx(s, x = data.frame(treat = c(1, 1)), verbose = FALSE)
  expect_identical(names(e_dup), c("treat = 1", "treat = 1 #1"))

  # Subsetting to anything but the whole object drops the grid and the class
  e3 <- e[3:4]
  expect_false(inherits(e3, "clarify_setx"))
  expect_s3_class(e3, "clarify_est")
  expect_null(attr(e3, "setx"))
  expect_null(attr(e3, "fd"))
  expect_good_clarify_est(e3)

  expect_s3_class(e[], "clarify_setx")
  expect_s3_class(e[1:4], "clarify_setx")
  expect_s3_class(e[names(e)], "clarify_setx")
  expect_false(inherits(e[4:1], "clarify_setx"))
  expect_false(inherits(e[-1], "clarify_setx"))

  # Errors and warnings
  expect_error(sim_setx(s, x = list(treatAAA = 1), verbose = FALSE),
               "not present in the original model")
  expect_error(sim_setx(s, x = list(1), verbose = FALSE),
               "grid data frame or a named list")
  expect_error(sim_setx(s, x = list(race = 1), verbose = FALSE),
               "was fit with type")
  expect_error(sim_setx(s, x = list(race = 1, age = "a"), verbose = FALSE),
               "were specified with different types")
  expect_warning(sim_setx(s, x = data.frame(z = 1), verbose = FALSE),
                 "does not contain any variables")
  expect_warning(sim_setx(s, x = list(treat = 1), outcome = "a", verbose = FALSE),
                 "ignored for univariate models")
})

test_that("sim_setx() computes first differences", {
  mdata <- readRDS(test_path("fixtures", "mdata.rds"))

  fit <- lm(re78 ~ treat * age + educ + race + re74, data = mdata)

  set.seed(123)
  s <- sim(fit, n = 5)

  e <- sim_setx(s, x = list(treat = 0, race = "hispan"),
                x1 = list(treat = 1, race = "hispan"),
                verbose = FALSE)

  expect_good_clarify_est(e)
  expect_true(attr(e, "fd"))
  expect_identical(names(e), c("treat = 0", "treat = 1", "FD"))

  p <- as.matrix(e)
  expect_equal(unname(p[, 3L]), unname(p[, 2L] - p[, 1L]))

  # Subsets of first differences are plain estimates that can be plotted
  e_sub <- e[1:2]
  expect_false(inherits(e_sub, "clarify_setx"))
  expect_s3_class(plot(e_sub), "ggplot")
  expect_null(attr(e["FD"], "setx"))

  out <- capture.output(print(e))
  expect_match(out, "First difference", all = FALSE)

  expect_error(sim_setx(s, x1 = list(treat = 1), verbose = FALSE),
               "must be specified")
  expect_error(sim_setx(s, x = list(treat = 0:1), x1 = list(treat = 1),
                        verbose = FALSE),
               "single reference unit")
  expect_error(sim_setx(s, x = list(treat = 0), x1 = list(treat = 0:1),
                        verbose = FALSE),
               "must identify a single unit")
  expect_error(sim_setx(s, x = list(treat = 0), x1 = list(age = 20),
                        verbose = FALSE),
               "the same variables must be specified")
  expect_error(sim_setx(s, x = list(treat = 0), x1 = list(treat = 0),
                        verbose = FALSE),
               "must be different")
})

test_that("sim_setx() works with multi-category outcomes and misim()", {
  skip_if_not_installed("MASS")

  mdata <- readRDS(test_path("fixtures", "mdata.rds"))
  mdata$Y_ord <- cut(mdata$re78, c(-Inf, 0, 5000, Inf), ordered_result = TRUE)

  fit <- MASS::polr(Y_ord ~ treat + age + educ, data = mdata, Hess = TRUE)

  s <- sim(fit, n = 5)

  expect_error(sim_setx(s, x = list(treat = 0:1), verbose = FALSE),
               "must be supplied with multivariate models")
  expect_error(sim_setx(s, x = list(treat = 0:1), outcome = "AAA",
                        verbose = FALSE),
               "nly the following values")

  e <- sim_setx(s, x = list(treat = 0:1), outcome = levels(mdata$Y_ord)[3L],
                verbose = FALSE)
  expect_good_clarify_est(e)

  m <- readRDS(test_path("fixtures", "model_list.rds"))
  s <- misim(m, n = 3)

  e <- sim_setx(s, x = list(treat = 0:1), verbose = FALSE)
  expect_good_clarify_est(e)
  expect_identical(names(e), c("treat = 0", "treat = 1"))
})

test_that("sim_setx() names single predictions by their settings", {
  mdata <- readRDS(test_path("fixtures", "mdata.rds"))

  fit <- lm(re78 ~ treat * age + educ + race + re74, data = mdata)

  s <- sim(fit, n = 5)

  expect_identical(names(sim_setx(s, x = list(treat = 1), verbose = FALSE)),
                   "treat = 1")
  expect_identical(names(sim_setx(s, x = list(treat = 1, race = "black"),
                                  verbose = FALSE)),
                   "treat = 1, race = \"black\"")
  expect_identical(names(sim_setx(s, x = data.frame(age = 30), verbose = FALSE)),
                   "age = 30")
  expect_identical(names(sim_setx(s, verbose = FALSE)), "Typical")

  # With several rows, only the predictors that vary are used
  expect_identical(names(sim_setx(s, x = list(treat = 0:1, race = "black"),
                                  verbose = FALSE)),
                   c("treat = 0", "treat = 1"))
})
