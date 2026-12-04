#' Transform and combine `<clarify_est>` objects
#'
#' `transform()` modifies a `<clarify_est>` object by allowing for the calculation of new quantities from the existing quantities without re-simulating them. `cbind()` binds `<clarify_est>` objects together.
#'
#' @param _data the `<clarify_est>` object to be transformed.
#' @param ... for `transform()`, arguments in the form `name = value`, where `name` is the name of a new quantity to be computed and `value` is an expression that is a function of the existing quantities corresponding to the new quantity to be computed. See Details. For `cbind()`, `<clarify_est>` objects to be combined.
#' @param deparse.level ignored.
#'
#' @details
#' For `transform()`, the expression on the right side of the `=` should use the names of the existing quantities (e.g., `` `E[Y(1)]` - `E[Y(0)]` ``), with `` ` `` appropriately included when the quantity name includes parentheses or brackets. Alternatively, it can use indexes prefixed by `.b`, e.g., `.b2 - .b1`, to refer to the corresponding quantity by position. This can aid in computing derived quantities of quantities with complicated names. (Note that if a quantity is named something like `.b1`, it will need to be referred to by position rather than name, as the position-based label takes precedence). See examples. Setting an existing value to `NULL` will remove that quantity from the object.
#'
#' `cbind()` does not rename the quantities or check for uniqueness of the names, so it is important to rename them yourself prior to combining the objects.
#'
#' @returns
#' A `<clarify_est>` object, either with new columns added (when using `transform()`) or combining the supplied `<clarify_est>` objects. Note that any attributes corresponding to the `sim_apply()` wrapper used (e.g., `sim_ame()`) are lost when using `cbind()` or when `transform()` adds a new quantity; they are kept when `transform()` only modifies or removes existing quantities. This can affect any helper functions (e.g., `plot()`) designed to work with the output of specific wrappers.
#'
#' @seealso [transform()], [cbind()], [sim()]
#'
#' @examplesIf rlang::is_installed("MatchIt")
#' data("lalonde", package = "MatchIt")
#'
#' # Fit the model
#' fit <- lm(re78 ~ treat * (age + educ + race +
#'              married + re74 + re75),
#'            data = lalonde)
#'
#' # Simulate coefficients
#' set.seed(123)
#' s <- sim(fit, n = 100)
#'
#' # Average adjusted predictions for `treat` within
#' # subsets of `race`
#' est_b <- sim_ame(s, var = "treat",
#'                  subset = race == "black")
#' est_b
#'
#' est_h <- sim_ame(s, var = "treat",
#'                  subset = race == "hispan")
#' est_h
#'
#' # Compute differences between adjusted predictions
#' est_b <- transform(est_b,
#'                    diff = `E[Y(1)]` - `E[Y(0)]`)
#' est_b
#'
#' est_h <- transform(est_h,
#'                    diff = `E[Y(1)]` - `E[Y(0)]`)
#' est_h
#'
#' # Bind estimates together after renaming
#' names(est_b) <- paste0(names(est_b), "_b")
#' names(est_h) <- paste0(names(est_h), "_h")
#'
#' est <- cbind(est_b, est_h)
#' est
#'
#' # Compute difference in race-specific differences
#' est <- transform(est,
#'                  `diff-diff` = .b6 - .b3)
#'
#' summary(est,
#'         parm = c("diff_b", "diff_h", "diff-diff"))
#'
#' # Remove last quantity by using `NULL`
#' transform(est, `diff-diff` = NULL)

#' @exportS3Method transform clarify_est
#' @name transform.clarify_est
transform.clarify_est <- function(`_data`, ...) {

  # Process dots to substitute .b{#} for corresponding value
  dots <- substitute(list(...))

  available_b <- sprintf(".b%s", seq_along(names(`_data`)))

  names_list <- names(`_data`) |>
    add_quotes("`") |>
    lapply(str2lang) |>
    setNames(available_b)

  for (i in seq_along(dots)[-1L]) {
    if (is_not_null(dots[[i]])) {
      dots[[i]] <- do.call("substitute", list(dots[[i]], names_list))
    }
  }

  try_catch({
    e <- eval(dots, as.data.frame(`_data`), parent.frame())
  })

  n <- nrow(`_data`)
  if (any_apply(e, function(e.) is_not_null(e.) && (length(e.) != n || !is.numeric(e.)))) {
    arg::err("all transformations must be vector operations of the variables in the original {.cls clarify_est} object")
  }

  e_original <- eval(dots, as.list(.attr(`_data`, "original")), parent.frame())

  inx <- match(names(e), names(`_data`))
  matched <- !is.na(inx)

  if (any(matched)) {
    nulls <- lengths(e[matched]) == 0L

    if (!all(nulls)) {
      for (i in seq_along(e)[matched][!nulls]) {
        `_data`[, inx[i]] <- e[[i]]
        attr(`_data`, "original")[inx[i]] <- as.numeric(e_original[i])
      }
    }

    if (any(nulls)) {
      `_data` <- `_data`[-inx[matched][nulls]]
    }
  }

  if (!all(matched)) {
    nulls <- lengths(e[!matched]) == 0L

    if (!all(nulls)) {
      new_e <- as.matrix(do.call("cbind", e[!matched][!nulls]))

      attr(new_e, "original") <- do.call("c", e_original[!matched][!nulls])
      attr(new_e, "sim_hash") <- .attr(`_data`, "sim_hash")

      class(new_e) <- c("clarify_est", class(new_e))

      return(cbind.clarify_est(`_data`, new_e))
    }
  }

  `_data`
}

#' @exportS3Method cbind clarify_est
#' @rdname transform.clarify_est
cbind.clarify_est <- function(..., deparse.level = 1) {
  if (...length() == 0L) {
    return(NULL)
  }

  hashes <- vector("list", ...length())
  obj <- vector("list", ...length())
  coefs <- vector("list", ...length())

  for (i in seq_along(obj)) {
    obj[[i]] <- ...elt(i)

    if (!inherits(obj[[i]], "clarify_est")) {
      arg::err("all supplied objects must be {.cls clarify_est} objects or the output of calls to {.fun sim_apply} or its wrappers")
    }

    hashes[i] <- list(.attr(obj[[i]], "sim_hash"))

    if (is_null(hashes[[i]]) || !rlang::is_string(hashes[[i]])) {
      arg::err("all supplied objects must be unmodified {.cls clarify_est} objects")
    }

    if (i > 1L && (hashes[[i]] != hashes[[1L]] || nrow(obj[[i]]) != nrow(obj[[1L]]))) {
      arg::err("all supplied objects must be calls of {.fun sim_apply} or its wrappers on the same {.cls clarify_sim} object")
    }

    coefs[[i]] <- coef(obj[[i]])
  }

  out <- do.call("cbind", lapply(obj, drop_sim_class))

  attr(out, "original") <- unlist(coefs)
  attr(out, "sim_hash") <- hashes[[1L]]

  class(out) <- c("clarify_est", class(out))

  out
}
