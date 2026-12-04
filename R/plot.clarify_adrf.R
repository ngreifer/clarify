#' Plot marginal predictions from `sim_adrf()`
#'
#' `plot.clarify_adrf()` plots the output of [sim_adrf()]. For the average dose-response function (ADRF, requested with `contrast = "adrf"` in `sim_adrf()`), this is a plot of the average marginal mean of the outcome against the requested values of the focal predictor; for the average marginal effect function (AMEF, requested with `contrast = "amef"` in `sim_adrf()`), this is a plot of the instantaneous average marginal effect of the focal predictor on the outcome against the requested values of the focal predictor.
#'
#' @inheritParams plot.clarify_est
#' @param x a `<clarify_adrf>` object resulting from a call to [sim_adrf()].
#' @param ci `logical`; whether to display confidence bands for the estimates. Default is `TRUE`.
#' @param method the method used to compute confidence bands. Can be `"wald"` to use a Normal approximation or `"quantile"` to use the simulated sampling distribution (default). See [summary.clarify_est()] for details. Abbreviations allowed.
#' @param baseline `logical`; whether to include a horizontal line at `y = 0` on the plot. Default is `FALSE` for the ADRF (since 0 might not be in the range of the outcome) and `TRUE` for the AMEF.
#' @param color the color of the line and confidence band in the plot.
#' @param simultaneous `logical`; whether confidence bands should be simultaneous or not (i.e., for nominal coverage of the whole effect curve); default is `FALSE`, but `TRUE` is recommended. See Details at [summary.clarify_est()] for details.
#' @param ... further arguments passed to [ggplot2::geom_line()] (e.g., `linewidth` or `linetype`).
#'
#' @returns
#' A `<ggplot>` object.
#'
#' @details
#' These plots are produced using [ggplot2::geom_line()] and [ggplot2::geom_ribbon()]. The confidence bands should be interpreted pointwise (i.e., they do not account for simultaneous inference) unless `simultaneous = TRUE`.
#'
#' @seealso
#' [summary.clarify_est()] for computing p-values and confidence intervals for the estimated quantities.
#'
#' @examples
#' ## See help("sim_adrf") for examples

#' @exportS3Method plot clarify_adrf
plot.clarify_adrf <- function(x,
                              ci = TRUE,
                              level = .95,
                              method = "quantile",
                              baseline = NULL,
                              color = "black",
                              simultaneous = FALSE,
                              ...) {

  arg::arg_flag(ci)

  at <- .attr(x, "at")
  var <- .attr(x, "var")
  contrast <- .attr(x, "contrast")
  by <- .attr(x, "by")
  by_id <- .attr(x, "by_id")

  if (is_null(baseline)) {
    baseline <- identical(contrast, "amef")
  }
  else {
    arg::arg_flag(baseline)
  }

  s <- {
    if (ci)
      summary.clarify_est(x, level = level, method = method,
                          simultaneous = simultaneous) |>
      as.data.frame()
    else
      data.frame(Estimate = coef(x))
  }

  names(s)[1L] <- "estimate"
  if (ci) {
    names(s)[2:3] <- c("lower", "upper")
  }

  s$at <- at

  if (is_null(by_id) || all_the_same(by_id)) {
    by <- NULL
  }
  else {
    by_labels <- .by_labels(.attr(x, "by_grid"))
    s$by <- factor(by_labels[by_id], levels = unique(by_labels[by_id]))
  }

  p <- ggplot(s, aes(x = .data$at))

  if (baseline) {
    p <- p + geom_hline(yintercept = 0)
  }

  if (is_null(by)) {
    if (ci) {
      p <- p +
        geom_ribbon(aes(ymin = .data$lower, ymax = .data$upper),
                    alpha = .3, fill = color)
    }

    p <- p + geom_line(aes(y = .data$estimate),
                       color = color, ...)
  }
  else {
    if (ci) {
      p <- p +
        geom_ribbon(aes(ymin = .data$lower, ymax = .data$upper,
                        fill = .data$by),
                    alpha = .3)
    }

    p <- p +
      geom_line(aes(y = .data$estimate, color = .data$by), ...) +
      labs(color = toString(by), fill = toString(by))
  }

  y_lab <- {
    if (is_null(contrast)) "E[Y|X]"
    else switch(contrast,
                adrf = sprintf("E[Y(%s)]", var),
                amef = sprintf("E[dY/d(%s)]", var))
  }

  p + labs(x = var, y = y_lab) +
    theme_bw()
}
