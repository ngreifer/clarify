#Functions for extracting information from models

# Get the coefficients from a model as a vector
# get_coefs <- function(fit) {
#
#   b <- try(marginaleffects::get_coef(fit), silent = TRUE)
#
#   if (!check_valid_coef(b)) {
#     arg::err("`sim()` was unable to extract a valid set of coefficients from the model fit; please supply coefficients to the `coefs` argument and a covariance matrix to the `vcov` argument")
#   }
#
#   b
# }

# Get the covariance from a model
# get_vcov <- function(fit, vcov = NULL) {
#   v <- try(marginaleffects::get_vcov(fit, vcov), silent = TRUE)
#
#   if (!check_valid_vcov(v)) {
#     arg::err("`sim()` was unable to extract a valid covariance matrix from the model fit; please supply a covariance matrix to the `vcov` argument")
#   }
#
#   v
# }

# Get the model degrees of freedom
## Assesses whether the model is linear and fit with OLS; if not,
## returns Inf. Linear models fit with MLE get Inf.
get_df <- function(fit) {

  if (!insight::is_model_supported(fit)) {
    return(Inf)
  }

  statistic <- insight::find_statistic(fit)

  if (identical(statistic, "chi-squared statistic")) {
    return(Inf)
  }

  df <- insight::get_df(fit, type = "wald", statistic = statistic)

  .single_df(df)
}

# A multivariate t distribution has one degrees of freedom, so when more than
# one value is returned (e.g., one per coefficient), the smallest is used,
# which gives the heaviest tails; missing values are ignored
.single_df <- function(df) {
  df <- df[!is.na(df)]

  if (is_null(df)) {
    return(Inf)
  }

  min(df)
}
