make_by_data <- function() {
  d <- readRDS(test_path("fixtures", "mdata.rds"))

  # A numeric variable whose values sort differently as strings, and a factor
  # whose levels are not in alphabetical order and include a comma
  d$grp <- ifelse(d$age < 25, 10, 2)
  d$f <- factor(ifelse(d$educ < 11, "a,b", "c"), levels = c("c", "a,b"))

  d
}

test_that("by subgroups are stored in order with their original types", {
  d <- make_by_data()

  fit <- lm(re78 ~ treat * age + grp + f + race, data = d)

  set.seed(123)
  s <- sim(fit, n = 5)

  e <- sim_ame(s, "treat", by = ~grp + f, verbose = FALSE)

  expect_good_clarify_est(e)
  expect_identical(attr(e, "by"), c("grp", "f"))

  expected_grid <- data.frame(grp = c(2, 2, 10, 10),
                              f = factor(c("c", "a,b", "c", "a,b"),
                                         levels = c("c", "a,b")))

  expect_identical(attr(e, "by_grid"), expected_grid)
  expect_identical(attr(e, "by_id"), rep(1:4, each = 2L))
  expect_identical(names(e),
                   c("E[Y(0)|2,c]", "E[Y(1)|2,c]",
                     "E[Y(0)|2,a,b]", "E[Y(1)|2,a,b]",
                     "E[Y(0)|10,c]", "E[Y(1)|10,c]",
                     "E[Y(0)|10,a,b]", "E[Y(1)|10,a,b]"))

  # Character vector `by` is the same as a formula
  e2 <- sim_ame(s, "treat", by = c("grp", "f"), verbose = FALSE)
  expect_identical(attr(e2, "by_grid"), expected_grid)
  expect_equal(e2, e)

  # Transformed variables are stored as plain vectors
  e3 <- sim_ame(s, "treat", by = ~I(age < 30), verbose = FALSE)
  expect_identical(attr(e3, "by_grid"),
                   data.frame(`I(age < 30)` = c(FALSE, TRUE),
                              check.names = FALSE))
  expect_identical(attr(e3, "by"), "I(age < 30)")

  # Subgroups present only after subsetting
  e4 <- sim_ame(s, "treat", by = ~grp, subset = f == "c", verbose = FALSE)
  expect_identical(attr(e4, "by_grid"), data.frame(grp = c(2, 10)))

  # No `by` means no subgroup attributes
  e5 <- sim_ame(s, "treat", verbose = FALSE)
  expect_null(attr(e5, "by"))
  expect_null(attr(e5, "by_grid"))
  expect_null(attr(e5, "by_id"))
})

test_that("sim_ame() estimates within subgroups match those from subset", {
  skip_if_not_installed("patrick")

  d <- make_by_data()

  fit <- glm(binY ~ treat * age + grp + f + race, data = d, family = binomial)

  set.seed(123)
  s <- sim(fit, n = 5)

  patrick::with_parameters_test_that(
    "{config}",
    {
      e <- sim_ame(s, var = var, by = ~grp + f, contrast = contrast,
                   verbose = FALSE)

      expect_good_clarify_est(e)

      by_grid <- attr(e, "by_grid")
      by_id <- attr(e, "by_id")

      expect_identical(nrow(by_grid), 4L)
      expect_identical(by_id, rep(seq_len(nrow(by_grid)), each = n_per_by))

      for (b in seq_len(nrow(by_grid))) {
        in_b <- d$grp == by_grid$grp[b] & d$f == by_grid$f[b]

        e_b <- do.call("sim_ame", list(s, var = var, subset = in_b,
                                       contrast = contrast, verbose = FALSE))

        expect_equal(unname(coef(e)[by_id == b]), unname(coef(e_b)))
        expect_equal(unname(as.matrix(e)[, by_id == b, drop = FALSE]), unname(as.matrix(e_b)))
      }
    },
    patrick::cases(
      list(config = "categorical", var = "treat", contrast = NULL,
           n_per_by = 2L),
      list(config = "categorical with contrast", var = "treat",
           contrast = "rd", n_per_by = 3L),
      list(config = "categorical grid", var = list(treat = 0:1, race = c("black", "white")),
           contrast = NULL, n_per_by = 4L),
      list(config = "continuous", var = "age", contrast = NULL,
           n_per_by = 1L),
      list(config = "continuous with set variable", var = list("age", treat = 0:1),
           contrast = NULL, n_per_by = 2L)
    )
  )
})

test_that("sim_adrf() estimates within subgroups match those from subset", {
  skip_if_not_installed("patrick")

  d <- make_by_data()

  fit <- glm(binY ~ treat * age + grp + f + race, data = d, family = binomial)

  set.seed(123)
  s <- sim(fit, n = 5)

  at <- c(20, 30, 40)

  patrick::with_parameters_test_that(
    "contrast = {contrast}",
    {
      e <- sim_adrf(s, "age", by = ~f + treat, at = at, contrast = contrast,
                    verbose = FALSE)

      expect_good_clarify_est(e)

      by_grid <- attr(e, "by_grid")
      by_id <- attr(e, "by_id")

      expect_identical(by_grid,
                       data.frame(f = factor(c("c", "c", "a,b", "a,b"),
                                             levels = c("c", "a,b")),
                                  treat = c(0L, 1L, 0L, 1L)))
      expect_identical(by_id, rep(1:4, each = length(at)))
      expect_identical(attr(e, "at"), rep(at, 4L))

      for (b in seq_len(nrow(by_grid))) {
        in_b <- d$f == by_grid$f[b] & d$treat == by_grid$treat[b]

        e_b <- do.call("sim_adrf", list(s, "age", subset = in_b, at = at,
                                        contrast = contrast, verbose = FALSE))

        expect_equal(unname(coef(e)[by_id == b]), unname(coef(e_b)))
        expect_equal(unname(as.matrix(e)[, by_id == b, drop = FALSE]), unname(as.matrix(e_b)))
      }
    },
    contrast = c("adrf", "amef")
  )
})

test_that("by variables with missing values yield an error", {
  d <- make_by_data()

  fit <- lm(re78 ~ treat * age + educ, data = d)
  s <- sim(fit, n = 5)

  expect_error(sim_ame(s, "treat", by = ~I(ifelse(age > 30, NA, educ)),
                       verbose = FALSE),
               "cannot contain missing values")
  expect_error(sim_adrf(s, "age", by = ~I(ifelse(age > 30, NA, educ)), n = 3,
                        verbose = FALSE),
               "cannot contain missing values")
  expect_error(sim_ame(s, "treat", by = 1, verbose = FALSE),
               "one-sided formula or character vector")
})

test_that("subsetting and arithmetic keep the subgroups correct", {
  d <- make_by_data()

  fit <- lm(re78 ~ treat * age + f, data = d)

  set.seed(123)
  s <- sim(fit, n = 5)

  e <- sim_adrf(s, "age", by = ~f, at = c(20, 30, 40), verbose = FALSE)

  # Subsetting keeps the full grid and subsets the index
  e2 <- e[4:6]
  expect_identical(attr(e2, "by_grid"), attr(e, "by_grid"))
  expect_identical(attr(e2, "by_id"), c(2L, 2L, 2L))
  expect_identical(attr(e2, "at"), c(20, 30, 40))

  e3 <- e[c("E[Y(30)|c]", "E[Y(30)|a,b]")]
  expect_identical(attr(e3, "by_id"), 1:2)
  expect_identical(attr(e3, "at"), c(30, 30))

  # Arithmetic within the same subgroups keeps them
  e4 <- 2 * e
  expect_identical(attr(e4, "by_id"), attr(e, "by_id"))
  expect_equal(coef(e4), 2 * coef(e))

  e5 <- e - e
  expect_identical(attr(e5, "by_grid"), attr(e, "by_grid"))

  # Arithmetic across subgroups drops them
  e6 <- e[4:6] - e[1:3]
  expect_null(attr(e6, "by"))
  expect_null(attr(e6, "by_grid"))
  expect_null(attr(e6, "by_id"))
  expect_equal(unname(coef(e6)), unname(coef(e)[4:6] - coef(e)[1:3]))
})

test_that("by subgroups work with misim()", {
  d <- make_by_data()

  set.seed(123)
  d_list <- lapply(1:3, function(i) {
    d$re78 <- d$re78 + rnorm(nrow(d), 0, 100)
    d
  })

  fits <- lapply(d_list, function(di) {
    lm(re78 ~ treat * age + grp + f, data = di)
  })

  s <- misim(fits, n = 3)

  e <- sim_ame(s, "treat", by = ~grp + f, contrast = "diff", verbose = FALSE)

  expect_good_clarify_est(e)
  expect_identical(attr(e, "by"), c("grp", "f"))
  expect_identical(nrow(attr(e, "by_grid")), 4L)
  expect_identical(attr(e, "by_id"), rep(1:4, each = 3L))

  e <- sim_adrf(s, "age", by = ~f, n = 4, verbose = FALSE)
  expect_good_clarify_est(e)
  expect_identical(attr(e, "by"), "f")
  expect_identical(attr(e, "by_id"), rep(1:2, each = 4L))

  # Subgroups that differ across imputations yield an error
  d_list[[2L]]$age <- pmin(d_list[[2L]]$age, 30)

  fits <- lapply(d_list, function(di) {
    lm(re78 ~ treat * age + grp + f, data = di)
  })

  s <- misim(fits, n = 3)

  expect_error(sim_ame(s, "treat", by = ~I(age > 30), verbose = FALSE),
               "must be the same in every imputed dataset")
})
