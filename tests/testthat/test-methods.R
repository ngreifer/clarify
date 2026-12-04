make_methods_sim <- function(n = 20) {
  mdata <- readRDS(test_path("fixtures", "mdata.rds"))

  fit <- lm(re78 ~ treat * age + educ + race + re74, data = mdata)

  set.seed(123)
  sim(fit, n = n)
}

test_that("sim_apply() passes coefficients and fits to FUN", {
  s <- make_methods_sim()

  # `coefs` argument receives the simulated coefficients
  e <- sim_apply(s, function(coefs) coefs[c("treat", "age")], verbose = FALSE)
  expect_good_clarify_est(e)
  expect_equal(unname(as.matrix(e)), unname(s$sim.coefs[, c("treat", "age")]))
  expect_equal(coef(e), s$coefs[c("treat", "age")])

  # `fit` argument receives the model with the coefficients replaced
  e <- sim_apply(s, function(fit) coef(fit)[c("treat", "age")], verbose = FALSE)
  expect_equal(unname(as.matrix(e)), unname(s$sim.coefs[, c("treat", "age")]))

  # Both, plus additional arguments through `...`
  e <- sim_apply(s, function(fit, coefs, k) {
    c(a = unname(coef(fit)["treat"]), b = k * unname(coefs["treat"]))
  }, k = 2, verbose = FALSE)
  expect_equal(unname(as.matrix(e)[, "b"]), 2 * unname(as.matrix(e)[, "a"]))

  # Neither, so the fit goes to the first argument; unnamed output gets names
  e <- sim_apply(s, function(m) unname(coef(m)[c("treat", "age")]), verbose = FALSE)
  expect_identical(names(e), c("est1", "est2"))

  # No FUN returns the simulated coefficients
  expect_warning(e <- sim_apply(s, verbose = TRUE), "not supplied")
  expect_equal(unname(as.matrix(e)), unname(s$sim.coefs))
  expect_no_warning(e <- sim_apply(s, FUN = NULL, verbose = TRUE))
  expect_equal(coef(e), s$coefs)

  out <- capture.output(print(e))
  expect_match(out[1L], "sim_apply")

  # Errors
  expect_error(sim_apply(s, function() 1, verbose = FALSE),
               "must accept one or more arguments")
  expect_error(sim_apply(s, function(fit) stop("bad"), verbose = FALSE),
               "failed to run on an initial check")
  expect_error(sim_apply(s, function(fit) NA_real_, verbose = FALSE),
               "o finite estimates")
  expect_error(sim_apply(1, function(fit) 1, verbose = FALSE))
})

test_that("sim_apply() handles simulations that fail to produce estimates", {
  s <- make_methods_sim()

  # The original coefficients are passed first, so simulated ones differ
  FUN <- function(coefs) {
    if (coefs["treat"] > s$coefs["treat"]) NULL
    else coefs[c("treat", "age")]
  }

  is_na_row <- s$sim.coefs[, "treat"] > s$coefs["treat"]

  expect_warning(e <- sim_apply(s, FUN, verbose = FALSE),
                 sprintf("%s\\s+of\\s+%s\\s+simulated\\s+draws", sum(is_na_row), nrow(s$sim.coefs)))

  expect_true(any(is_na_row))
  expect_true(all(is.na(as.matrix(e)[is_na_row, ])))
  expect_equal(unname(as.matrix(e)[!is_na_row, ]),
               unname(s$sim.coefs[!is_na_row, c("treat", "age")]))

  expect_warning(summary(e), "values are present")

  FUN <- function(coefs) {
    if (coefs["treat"] > s$coefs["treat"]) coefs["treat"]
    else coefs[c("treat", "age")]
  }
  expect_error(sim_apply(s, FUN, verbose = FALSE),
               "same length")

  FUN <- function(coefs) {
    if (coefs["treat"] > s$coefs["treat"]) Inf
    else coefs["treat"]
  }
  expect_warning(sim_apply(s, FUN, verbose = FALSE),
                 "infinite\\s+values")
})

test_that("sim_apply() with custom coefficients requires a coefs argument", {
  s <- sim(coefs = c(a = 1, b = 2), vcov = diag(2), n = 10)

  expect_good_clarify_sim(s)
  expect_false(attr(s, "use_fit"))

  e <- sim_apply(s, function(coefs) coefs["a"] - coefs["b"], verbose = FALSE)
  expect_equal(unname(coef(e)), -1)

  expect_warning(e <- sim_apply(s, function(fit, coefs) coefs["a"], verbose = FALSE),
                 "will be ignored")
  expect_error(sim_apply(s, function(fit) 1, verbose = FALSE),
               "must accept a `coefs` argument")
})

test_that("clarify_est methods work", {
  s <- make_methods_sim()

  e <- sim_ame(s, "treat", verbose = FALSE)

  # names<-
  e2 <- e
  names(e2) <- c("a", "b")
  expect_identical(names(e2), c("a", "b"))
  expect_identical(names(coef(e2)), c("a", "b"))
  expect_good_clarify_est(e2)

  # [
  expect_identical(e[], e)
  expect_identical(names(e[2]), "E[Y(1)]")
  expect_identical(names(e["E[Y(1)]"]), "E[Y(1)]")
  expect_error(e[1, 1], "can only be subset")

  # Ops
  d <- e[2] - e[1]
  expect_good_clarify_est(d)
  expect_equal(unname(as.matrix(d)), unname(as.matrix(e)[, 2, drop = FALSE] - as.matrix(e)[, 1, drop = FALSE]))
  expect_equal(unname(coef(d)), unname(coef(e)[2] - coef(e)[1]))

  m <- -e
  expect_equal(coef(m), -coef(e))
  expect_equal(as.matrix(m), -as.matrix(e))

  r <- 1 / e
  expect_equal(unname(coef(r)), unname(1 / coef(e)))
  expect_equal(unname(as.matrix(r)), unname(1 / as.matrix(e)))

  expect_error(e > 1, "nly mathematical operations")
  expect_error(e[1] - e, "equal number of estimated quantities")

  e_rd <- sim_ame(s, "treat", contrast = "rd", verbose = FALSE)
  expect_warning(e_rd[1] - sim_apply(s, function(coefs) coefs["treat"], verbose = FALSE),
                 "should only be used")
  expect_null(attr(e_rd[3] * 2, "contrast"))

  s2 <- make_methods_sim()
  e_other <- sim_ame(s2, "treat", verbose = FALSE)
  attr(e_other, "sim_hash") <- "other"
  expect_error(e - e_other, "same .clarify_sim. object")

  a1 <- sim_adrf(s, "age", at = c(20, 30), verbose = FALSE)
  a2 <- sim_adrf(s, "age", at = c(20, 40), verbose = FALSE)
  expect_error(a1 - a2, "same values of `at`")

  # Coercion
  expect_identical(class(as.matrix(e)), c("matrix", "array"))
  expect_null(attr(as.matrix(e), "original"))
  expect_s3_class(as.data.frame(e), "data.frame")
  expect_identical(names(as.data.frame(e)), names(e))

  expect_error(colnames(e), "Use `names\\(\\)` instead")
  expect_error(dimnames(e) <- list(NULL, c("a", "b")), "Use `names\\(\\)` instead")

  # vcov() and str()
  expect_equal(unname(vcov(e)), unname(cov(as.matrix(e))))

  out <- capture.output(str(e))
  expect_match(out[1L], "clarify_ame")
  expect_match(out, "attr\\(\\*, \"original\"\\)", all = FALSE)

  # print() truncates long outputs
  e_long <- sim_apply(s, FUN = NULL)
  out <- capture.output(print(e_long, max.ests = 4))
  expect_match(out, "rows omitted", all = FALSE)
  expect_error(print(e_long, digits = "a"))
})

test_that("summary() and confint() handle their arguments", {
  s <- make_methods_sim(n = 100)

  e <- sim_ame(s, "treat", contrast = "diff", verbose = FALSE)

  sm <- summary(e)
  expect_identical(colnames(sm), c("Estimate", "2.5 %", "97.5 %"))
  expect_identical(rownames(sm), names(e))

  sm <- summary(e, parm = "Diff", null = 0)
  expect_identical(rownames(sm), "Diff")
  expect_true("P-value" %in% colnames(sm))

  sm_w <- summary(e, parm = 3, null = 0, method = "wald")
  expect_identical(colnames(sm_w),
                   c("Estimate", "2.5 %", "97.5 %", "Std. Error", "Z value", "P-value"))
  expect_equal(sm_w[, "Std. Error"], sd(as.matrix(e)[, 3]))

  # Named `null` applies only to the named estimates
  sm <- summary(e, null = c(Diff = 0))
  expect_true(all(is.na(sm[1:2, "P-value"])))
  expect_false(is.na(sm[3, "P-value"]))

  # `null` with one value per estimate
  sm <- summary(e, null = c(NA, NA, 0))
  expect_false(is.na(sm[3, "P-value"]))

  expect_error(summary(e, null = c(AAA = 0)),
               "correspond to estimates in the supplied")
  expect_error(summary(e, parm = 1:2, null = c(Diff = 0)),
               "correspond to estimates specified in")
  expect_error(summary(e, null = c(0, 0)),
               "must have length 1 or length equal")
  expect_error(summary(e, parm = TRUE),
               "numeric or character vector")
  expect_error(confint(e, parm = TRUE),
               "numeric or character vector")
  expect_error(confint(e, level = 1))

  out <- capture.output(print(summary(e, null = 0)))
  expect_match(out[1L], "Estimate")

  # One estimate: out-of-range `parm` is ignored with a warning
  expect_warning(summary(e[3], parm = 2), "only one estimate")

  # Tampered objects
  e_bad <- e
  attr(e_bad, "original") <- NULL
  expect_error(summary(e_bad), "malformed")

  ci <- confint(e, level = .9, method = "wald")
  expect_equal(unname(ci[, 2] - ci[, 1]),
               unname(2 * qnorm(.95) * apply(as.matrix(e), 2, sd)))
})

test_that("sim() and misim() check their arguments and print", {
  mdata <- readRDS(test_path("fixtures", "mdata.rds"))

  fit <- lm(re78 ~ treat * age + educ + race + re74, data = mdata)

  s <- sim(fit, n = 5)

  out <- capture.output(print(s))
  expect_match(out[1L], "clarify_sim")
  expect_match(out, "multivariate t\\(", all = FALSE)
  expect_match(out, "original fitting function call", all = FALSE)

  expect_error(sim(fit, n = 5, coefs = "a"),
               "must be a vector of coefficients or a function")
  expect_error(sim(fit, n = 5, coefs = function(f) "a"),
               "must be a numeric vector")
  expect_error(sim(fit, n = 5, vcov = matrix(1:4, 2)),
               "square, symmetric")
  expect_error(sim(fit, n = 5, dist = "t(a)"),
               "must be a positive number")
  expect_error(sim(n = 5, vcov = diag(2)),
               "must be supplied when `fit` is not specified")
  expect_error(sim(coefs = 1:2, n = 5),
               "must be supplied when `fit` is not specified")
  expect_error(sim(coefs = 1:2, vcov = "HC3", n = 5),
               "must be supplied when `vcov` is a not supplied as a matrix")
  expect_warning(sim(list(coefficients = 1), coefs = 1, vcov = matrix(1), n = 5),
                 "not detected to be a regression model")

  e <- sim_ame(s, "treat", verbose = FALSE)
  expect_error(sim_ame(s, "treat", verbose = "a"))

  m <- readRDS(test_path("fixtures", "model_list.rds"))

  ms <- misim(m, n = 3)
  out <- capture.output(print(ms))
  expect_match(out[1L], "clarify_misim")
  expect_match(out, "multivariate normal", all = FALSE)

  ms <- misim(m, n = 3, dist = rep(c("normal", "t(100)"), length.out = length(m)))
  out <- capture.output(print(ms))
  expect_match(out, "multiple different multivariate distributions", all = FALSE)

  expect_error(misim(m, n = 3, dist = c("normal", "t(100)")),
               "as many values as there are imputations")
  expect_error(misim(n = 3, coefs = coef(m[[1]]), vcov = vcov(m[[1]])),
               "at least one of `coefs` or `vcov` must be a list")
  expect_error(misim(list(1, 2), n = 3),
               "list of model fits")
})

test_that("sim_apply() passes coefficients and fits to FUN after misim()", {
  m <- readRDS(test_path("fixtures", "model_list.rds"))

  set.seed(123)
  s <- misim(m, n = 3)

  e1 <- sim_apply(s, function(coefs) coefs["treat"], verbose = FALSE)
  expect_good_clarify_est(e1)
  expect_equal(unname(as.matrix(e1)[, 1L]), unname(s$sim.coefs[, "treat"]))
  expect_equal(unname(coef(e1)), unname(colMeans(s$coefs)["treat"]))

  e2 <- sim_apply(s, function(fit) coef(fit)["treat"], verbose = FALSE)
  expect_equal(e2, e1)

  e3 <- sim_apply(s, function(fit, coefs) coef(fit)["treat"] - coefs["treat"],
                  verbose = FALSE)
  expect_true(all(as.matrix(e3) == 0))

  e4 <- sim_apply(s, function(m) coef(m)["treat"], verbose = FALSE)
  expect_equal(e4, e1)

  e5 <- sim_apply(s, FUN = NULL)
  expect_equal(coef(e5), colMeans(s$coefs))

  expect_error(sim_apply(s, function(fit) stop("bad"), verbose = FALSE),
               "failed to run on an initial check")
})

test_that("transform() and cbind() check their arguments", {
  s <- make_methods_sim()

  e <- sim_ame(s, "treat", verbose = FALSE)

  # Replacing an existing quantity
  e2 <- transform(e, `E[Y(1)]` = 2 * `E[Y(1)]`)
  expect_equal(unname(coef(e2)[2L]), 2 * unname(coef(e)[2L]))
  expect_equal(unname(as.matrix(e2)[, 2L]), 2 * unname(as.matrix(e)[, 2L]))

  expect_error(transform(e, x = 1),
               "must be vector operations")
  expect_error(transform(e, x = as.character(.b1)),
               "must be vector operations")

  expect_null(cbind.clarify_est())
  expect_error(cbind(e, 1), "must be .clarify_est. objects")

  e_bad <- e
  attr(e_bad, "sim_hash") <- NULL
  expect_error(cbind(e, e_bad), "unmodified")

  e_other <- e
  attr(e_other, "sim_hash") <- "other"
  expect_error(cbind(e, e_other), "same .clarify_sim. object")
})

test_that("arithmetic with a vector applies one value per estimate", {
  s <- make_methods_sim()

  e <- sim_ame(s, "treat", verbose = FALSE)

  r <- e - c(0, 1000)
  expect_equal(unname(as.matrix(r)), unname(sweep(as.matrix(e), 2L, c(0, 1000))))
  expect_equal(unname(coef(r)), unname(coef(e) - c(0, 1000)))

  r <- c(1, 2) * e
  expect_equal(unname(as.matrix(r)), unname(sweep(as.matrix(e), 2L, c(1, 2), "*")))
  expect_equal(unname(coef(r)), unname(c(1, 2) * coef(e)))

  # A scalar still applies to every estimate
  expect_equal(unname(as.matrix(e + 1)), unname(as.matrix(e) + 1))

  expect_error(e - c(1, 2, 3), "length 1 or equal to the number of estimated quantities")
})

test_that("summary() and confint() handle ties and missing draws", {
  s <- make_methods_sim()

  # Every draw equals the null value, so the p-value is 1
  e <- sim_apply(s, function(coefs) c(a = 0, b = unname(coefs["treat"])), verbose = FALSE)
  sm <- summary(e, null = 0)
  expect_equal(unname(sm["a", "P-value"]), 1)
  expect_true(all(sm[, "P-value"] <= 1))

  # Wald inference is not possible with NA draws
  FUN <- function(coefs) {
    if (coefs["treat"] > s$coefs["treat"]) NULL
    else coefs[c("treat", "age")]
  }

  e <- suppressWarnings(sim_apply(s, FUN, verbose = FALSE))

  expect_error(confint(e, method = "wald"), "Wald-based inference cannot be used")
  expect_error(summary(e, null = 0, method = "wald"), "Wald-based inference cannot be used")
  expect_error(plot(e, method = "wald"), "Wald-based inference cannot be used")

  # The NA warning is given once
  w <- character()
  withCallingHandlers(summary(e),
                      warning = function(cnd) {
                        w <<- c(w, conditionMessage(cnd))
                        invokeRestart("muffleWarning")
                      })
  expect_length(w, 1L)
})

test_that("sim() gives informative errors for bad dimensions and degrees of freedom", {
  mdata <- readRDS(test_path("fixtures", "mdata.rds"))

  fit <- lm(re78 ~ treat + age + educ, data = mdata)

  expect_error(sim(fit, n = 5, dist = "t(0)"), "must be a positive number")
  expect_error(sim(fit, n = 5, dist = "t(-1)"), "must be a positive number")

  expect_error(sim(fit, n = 5, coefs = c(1, 2, 3), vcov = "HC3"),
               "computed using the argument supplied to `vcov`")
  expect_error(sim(fit, n = 5, coefs = c(1, 2, 3)),
               "must have length equal to the dimensions")
})

test_that("wrappers name themselves in errors when called through do.call()", {
  s0 <- sim(coefs = c(a = 1), vcov = matrix(1), n = 3)

  expect_error(do.call(sim_ame, list(s0, "a", verbose = FALSE)),
               "`sim_ame\\(\\)` can only be used")
  expect_error(do.call(sim_adrf, list(s0, "a", verbose = FALSE)),
               "`sim_adrf\\(\\)` can only be used")
  expect_error(do.call(sim_setx, list(s0, verbose = FALSE)),
               "`sim_setx\\(\\)` can only be used")

  expect_error(sim_ame(verbose = FALSE), "must be supplied")
})

test_that("a single degrees of freedom is used when several are returned", {
  expect_identical(clarify:::.single_df(c(10, 20, Inf)), 10)
  expect_identical(clarify:::.single_df(c(NA, 5)), 5)
  expect_identical(clarify:::.single_df(NA_real_), Inf)
  expect_identical(clarify:::.single_df(NULL), Inf)
  expect_identical(clarify:::.single_df(Inf), Inf)

  mdata <- readRDS(test_path("fixtures", "mdata.rds"))
  fit <- lm(re78 ~ treat + age, data = mdata)

  local_mocked_bindings(get_df = function(...) c(30, 10, Inf), .package = "insight")

  s <- sim(fit, n = 5)
  expect_identical(attr(s, "dist"), "t(10)")
  expect_good_clarify_sim(s)
})
