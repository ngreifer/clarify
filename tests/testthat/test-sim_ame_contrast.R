test_that("sim_ame() computes each contrast correctly", {
  skip_if_not_installed("patrick")

  mdata <- readRDS(test_path("fixtures", "mdata.rds"))

  fit <- glm(binY ~ treat * age + educ + race + re74, data = mdata,
             family = binomial)

  set.seed(123)
  s <- sim(fit, n = 5)

  srr <- function(p0, p1) {
    (p1 > p0) * (1 - (1 - p1) / (1 - p0)) + (p1 < p0) * (p1 / p0 - 1)
  }

  patrick::with_parameters_test_that(
    "contrast = {contrast}",
    {
      e <- sim_ame(s, "treat", contrast = contrast, verbose = FALSE)

      expect_good_clarify_est(e)
      expect_identical(names(e), c("E[Y(0)]", "E[Y(1)]", label))

      p <- as.matrix(e)
      expect_equal(unname(p[, 3L]), fn(p[, 1L], p[, 2L]))
      expect_equal(unname(coef(e)[3L]), fn(coef(e)[[1L]], coef(e)[[2L]]))

      # Within subgroups, each contrast follows its subgroup's predictions
      e <- sim_ame(s, "treat", by = ~race, contrast = contrast, verbose = FALSE)

      expect_identical(names(e)[1:3],
                       c("E[Y(0)|black]", "E[Y(1)|black]",
                         sprintf("%s[black]", label)))

      p <- as.matrix(e)
      for (b in 0:2) {
        expect_equal(unname(p[, 3L * b + 3L]),
                     fn(p[, 3L * b + 1L], p[, 3L * b + 2L]))
      }

      # Contrasts are not case sensitive
      e2 <- sim_ame(s, "treat", by = ~race, contrast = toupper(contrast),
                    verbose = FALSE)
      expect_equal(e2, e)
    },
    patrick::cases(
      list(contrast = "diff", label = "Diff", fn = function(p0, p1) p1 - p0),
      list(contrast = "rd", label = "RD", fn = function(p0, p1) p1 - p0),
      list(contrast = "nnt", label = "NNT", fn = function(p0, p1) 1 / (p1 - p0)),
      list(contrast = "rr", label = "RR", fn = function(p0, p1) p1 / p0),
      list(contrast = "irr", label = "IRR", fn = function(p0, p1) p1 / p0),
      list(contrast = "log(rr)", label = "log(RR)", fn = function(p0, p1) log(p1 / p0)),
      list(contrast = "log(irr)", label = "log(IRR)", fn = function(p0, p1) log(p1 / p0)),
      list(contrast = "sr", label = "SR", fn = function(p0, p1) (1 - p1) / (1 - p0)),
      list(contrast = "log(sr)", label = "log(SR)", fn = function(p0, p1) log((1 - p1) / (1 - p0))),
      list(contrast = "srr", label = "SRR", fn = srr),
      list(contrast = "grrr", label = "GRRR", fn = srr),
      list(contrast = "or", label = "OR", fn = function(p0, p1) (p1 / (1 - p1)) / (p0 / (1 - p0))),
      list(contrast = "log(or)", label = "log(OR)", fn = function(p0, p1) log((p1 / (1 - p1)) / (p0 / (1 - p0))))
    )
  )
})

test_that("sim_ame() names estimates of continuous variables supplied in a list", {
  mdata <- readRDS(test_path("fixtures", "mdata.rds"))

  fit <- lm(re78 ~ treat * age + educ + race + re74, data = mdata)

  s <- sim(fit, n = 5)

  e1 <- sim_ame(s, list(age = NULL), verbose = FALSE)
  expect_identical(names(e1), "E[dY/d(age)]")
  expect_equal(e1, sim_ame(s, "age", verbose = FALSE), ignore_attr = "var")

  e2 <- sim_ame(s, list(age = NULL), by = ~treat, verbose = FALSE)
  expect_identical(names(e2), c("E[dY/d(age)|0]", "E[dY/d(age)|1]"))

  e3 <- sim_ame(s, list(treat = 0:1, "age"), verbose = FALSE)
  expect_identical(names(e3), c("E[dY(0)/d(age)]", "E[dY(1)/d(age)]"))

  e4 <- sim_ame(s, list(treat = 0:1, "age"), by = ~race, verbose = FALSE)
  expect_identical(names(e4)[1:2], c("E[dY(0)/d(age)|black]", "E[dY(1)/d(age)|black]"))

  expect_error(sim_ame(s, c("age", "educ"), verbose = FALSE),
               "nly one continuous variable")
  expect_error(sim_ame(s, 1, verbose = FALSE),
               "named list with their values")
  expect_error(sim_ame(s, verbose = FALSE),
               "must be supplied")
  expect_error(sim_ame(s, "age", eps = 0, verbose = FALSE))
})

test_that("sim_ame() prints", {
  mdata <- readRDS(test_path("fixtures", "mdata.rds"))

  fit <- lm(re78 ~ treat * age + educ + race + married + re74, data = mdata)

  set.seed(123)
  s <- sim(fit, n = 5)

  out <- capture.output(print(sim_ame(s, "age", verbose = FALSE)))
  expect_match(out[1L], "sim_ame")
  expect_match(out, "Average marginal effect of `age`", all = FALSE)

  out <- capture.output(print(sim_ame(s, list("age", treat = 1), verbose = FALSE)))
  expect_match(out, "with `treat` set to 1", all = FALSE)

  out <- capture.output(print(sim_ame(s, list(treat = 1), verbose = FALSE)))
  expect_match(out, "Average adjusted predictions", all = FALSE)
  expect_match(out, "with `treat` set to 1", all = FALSE)

  out <- capture.output(print(sim_ame(s, list(race = NULL, treat = 1),
                                      by = ~married, verbose = FALSE),
                       max.ests = 4))
  expect_match(out, "Average adjusted predictions for `race`", all = FALSE)
  expect_match(out, "with `treat` set to 1", all = FALSE)
  expect_match(out, "within levels of `married`", all = FALSE)
  expect_match(out, "rows omitted", all = FALSE)
})

test_that("sim_ame() warns about ignored contrasts and names bad values", {
  mdata <- readRDS(test_path("fixtures", "mdata.rds"))

  fit <- lm(re78 ~ treat * age + educ + race, data = mdata)

  s <- sim(fit, n = 5)

  expect_warning(e <- sim_ame(s, list(treat = 1), contrast = "diff", verbose = FALSE),
                 "only one average adjusted prediction")
  expect_identical(names(e), "E[Y(1)]")

  expect_error(sim_ame(s, list(race = c("black", "AAA")), verbose = FALSE),
               'var\\[\\["race"\\]\\]')
})

test_that("subset can refer to objects in the calling function after misim()", {
  m <- readRDS(test_path("fixtures", "model_list.rds"))

  set.seed(123)
  s <- misim(m, n = 2)

  f <- function(k) {
    sim_ame(s, "treat", subset = age > k, verbose = FALSE)
  }

  e <- f(30)
  expect_good_clarify_est(e)

  e2 <- sim_ame(s, "treat", subset = age > 30, verbose = FALSE)
  expect_equal(e, e2)

  g <- function(k) {
    sim_adrf(s, "age", subset = educ > k, at = c(20, 30), verbose = FALSE)
  }

  expect_good_clarify_est(g(10))
})

test_that("sim_ame() gives the same results however the predictions are chunked", {
  skip_if_not_installed("patrick")

  mdata <- readRDS(test_path("fixtures", "mdata.rds"))

  fit <- glm(binY ~ treat * age + educ + race + married + re74, data = mdata,
             family = binomial)

  set.seed(123)
  s <- sim(fit, n = 5)

  patrick::with_parameters_test_that(
    "{config}",
    {
      e_one <- do.call("sim_ame", c(list(s), args, verbose = FALSE))

      # Room for exactly two copies of the data per prediction, one, and less
      # than one (each setting is then predicted alone)
      for (max_rows in nrow(mdata) * c(2, 1, .5)) {
        rlang::local_options(clarify.max_rows = max_rows)

        e_chunked <- do.call("sim_ame", c(list(s), args, verbose = FALSE))

        expect_equal(e_chunked, e_one)
      }
    },
    patrick::cases(
      list(config = "categorical grid", args = list(var = list(treat = 0:1, race = NULL))),
      list(config = "categorical with contrast and by",
           args = list(var = "treat", contrast = "rr", by = ~married)),
      list(config = "continuous", args = list(var = "age")),
      list(config = "continuous with set values and by",
           args = list(var = list("age", race = NULL), by = ~treat))
    )
  )
})
