test_that("plots build without warnings", {
  skip_if_not_installed("patrick")

  mdata <- readRDS(test_path("fixtures", "mdata.rds"))

  fit <- glm(binY ~ treat * age + educ + race + re74, data = mdata,
             family = binomial)

  set.seed(123)
  s <- sim(fit, n = 20)

  ame <- sim_ame(s, "treat", contrast = "rd", verbose = FALSE)
  adrf <- sim_adrf(s, "age", n = 5, verbose = FALSE)
  amef_by <- sim_adrf(s, "age", n = 5, by = ~treat + race, contrast = "amef",
                      verbose = FALSE)
  setx_cat <- sim_setx(s, x = list(treat = 0:1, race = c("black", "white")),
                       verbose = FALSE)
  setx_cont <- sim_setx(s, x = list(age = c(20, 30, 40), treat = 0:1),
                        verbose = FALSE)
  setx_one <- sim_setx(s, x = list(age = c(20, 30, 40)), verbose = FALSE)
  setx_typ <- sim_setx(s, verbose = FALSE)
  setx_fd <- sim_setx(s, x = list(treat = 0), x1 = list(treat = 1),
                      verbose = FALSE)

  patrick::with_parameters_test_that(
    "{config}",
    {
      p <- do.call("plot", c(list(obj), args))

      expect_s3_class(p, "ggplot")
      expect_no_warning(ggplot2::ggplot_build(p))
    },
    patrick::cases(
      list(config = "clarify_est", obj = ame, args = list()),
      list(config = "clarify_est, one parm", obj = ame, args = list(parm = "RD")),
      list(config = "clarify_est, reference", obj = ame, args = list(reference = TRUE)),
      list(config = "clarify_est, no CI", obj = ame, args = list(ci = FALSE)),
      list(config = "clarify_est, Wald", obj = ame, args = list(method = "wald")),
      list(config = "clarify_est, simultaneous", obj = ame, args = list(simultaneous = TRUE)),
      list(config = "ADRF", obj = adrf, args = list()),
      list(config = "ADRF, no CI", obj = adrf, args = list(ci = FALSE)),
      list(config = "ADRF, baseline", obj = adrf, args = list(baseline = TRUE)),
      list(config = "AMEF by", obj = amef_by, args = list(simultaneous = TRUE)),
      list(config = "AMEF by, no CI", obj = amef_by, args = list(ci = FALSE)),
      list(config = "AMEF by, one subgroup", obj = amef_by[1:5], args = list()),
      list(config = "setx, categorical", obj = setx_cat, args = list()),
      list(config = "setx, categorical, other var", obj = setx_cat, args = list(var = "race")),
      list(config = "setx, categorical, no CI", obj = setx_cat, args = list(ci = FALSE)),
      list(config = "setx, continuous", obj = setx_cont, args = list()),
      list(config = "setx, continuous, no CI", obj = setx_cont, args = list(ci = FALSE)),
      list(config = "setx, one variable", obj = setx_one, args = list()),
      list(config = "setx, typical", obj = setx_typ, args = list()),
      list(config = "setx, first difference", obj = setx_fd, args = list())
    )
  )
})

test_that("plot.clarify_adrf() groups estimates by subgroup", {
  mdata <- readRDS(test_path("fixtures", "mdata.rds"))

  fit <- glm(binY ~ treat * age + educ + race + re74, data = mdata,
             family = binomial)

  set.seed(123)
  s <- sim(fit, n = 20)

  e <- sim_adrf(s, "age", at = c(20, 30, 40), by = ~treat + race,
                verbose = FALSE)

  p <- plot(e)
  b <- ggplot2::ggplot_build(p)

  line_data <- b$data[[2L]]
  expect_identical(nrow(line_data), ncol(e))
  expect_identical(length(unique(line_data$group)), 6L)
  expect_equal(line_data$y, unname(coef(e))[order(attr(e, "by_id"), attr(e, "at"))])

  expect_identical(ggplot2::get_labs(p)$colour, "treat, race")
  expect_identical(ggplot2::get_labs(p)$x, "age")
  expect_identical(ggplot2::get_labs(p)$y, "E[Y(age)]")

  expect_identical(levels(p$data$by),
                   c("0,black", "0,hispan", "0,white",
                     "1,black", "1,hispan", "1,white"))

  # A single subgroup has no legend
  p1 <- plot(e[1:3])
  expect_null(p1$data$by)

  # Subgroups are dropped after differencing across them
  p2 <- plot(e[4:6] - e[1:3], ci = FALSE)
  expect_null(p2$data$by)
  expect_identical(nrow(ggplot2::ggplot_build(p2)$data[[1L]]), 3L)
})

test_that("plot.clarify_est() checks its arguments", {
  mdata <- readRDS(test_path("fixtures", "mdata.rds"))

  fit <- lm(re78 ~ treat * age + educ + race + re74, data = mdata)

  set.seed(123)
  s <- sim(fit, n = 20)

  e <- sim_ame(s, "treat", verbose = FALSE)

  expect_error(plot(e, parm = "AAA"), "not the name")
  expect_error(plot(e, parm = 5), "must be between 1 and")
  expect_error(plot(e, ci = 1))
  expect_error(plot(e, reference = "a"))

  setx <- sim_setx(s, x = list(treat = 0:1, race = c("black", "white")),
                   verbose = FALSE)
  expect_error(plot(setx, var = "age"),
               "must be the name of a predictor set to be varying")

  setx1 <- sim_setx(s, x = list(treat = 0:1), verbose = FALSE)
  expect_warning(plot(setx1, var = "age"), "gnoring")

  setx0 <- sim_setx(s, verbose = FALSE)
  expect_warning(plot(setx0, var = "age"), "gnoring")

  setx_fd <- sim_setx(s, x = list(treat = 0), x1 = list(treat = 1),
                      verbose = FALSE)
  expect_warning(plot(setx_fd, var = "age"), "gnoring")
})

test_that("plot.clarify_adrf() passes ... to geom_line()", {
  mdata <- readRDS(test_path("fixtures", "mdata.rds"))

  fit <- lm(re78 ~ treat * age + educ, data = mdata)

  set.seed(123)
  s <- sim(fit, n = 20)

  e <- sim_adrf(s, "age", at = c(20, 30, 40), verbose = FALSE)
  e_by <- sim_adrf(s, "age", at = c(20, 30, 40), by = ~treat, verbose = FALSE)

  for (obj in list(e, e_by)) {
    p <- plot(obj, linewidth = 2, linetype = "dashed")

    line_layer <- Filter(function(l) inherits(l$geom, "GeomLine"), p$layers)[[1L]]
    expect_identical(line_layer$aes_params$linewidth, 2)
    expect_identical(line_layer$aes_params$linetype, "dashed")
    expect_no_warning(ggplot2::ggplot_build(p))
  }
})
