#' Normal-Inverse Wishart Posterior
#'
#' Computes the posterior distribution based on a normal-inverse wishart prior
#' for the market.
#'
#' A value of 1 for the confidence parameters means the user gives the same relative
#' importance for the historical data and the prior.
#'
#' @param mean_sample A \code{double} with the sample location parameter.
#' @param cov_sample A \code{matrix} with the sample dispersion parameter.
#' @param mean_prior A \code{double} with the prior location parameter.
#' @param cov_prior A \code{matrix} with the prior dispersion parameter.
#' @param confidence_in_mean A \code{double} with the relative
#' confidence in the prior location parameter.
#' @param confidence_in_cov  A \code{double} with the relative
#' confidence in the prior dispersion parameter.
#' @param sample_size A \code{integer} with the length in the sample data used to
#' estimate mean_sample and cov_sample.
#'
#' @return A \code{list} of length 4.
#' @export
#'
#' @examples
#' x <- diff(log(EuStockMarkets))
#'
#' niw_posterior(
#'   mean_sample = colMeans(x),
#'   cov_sample  = cov(x),
#'   mean_prior  = rep(0, 4),
#'   cov_prior   = diag(1, 4, 4),
#'   confidence_in_mean = 0.7,
#'   confidence_in_cov  = 1.3,
#'   sample_size = 100
#' )
niw_posterior <- function(mean_sample, cov_sample, mean_prior, cov_prior, confidence_in_mean, confidence_in_cov, sample_size) {

  N <- vctrs::vec_size(mean_sample) # number of assets

  assertthat::assert_that(assertthat::is.number(confidence_in_mean))
  assertthat::assert_that(assertthat::is.number(confidence_in_cov))
  assertthat::assert_that(assertthat::is.number(sample_size))

  # parameter checks
  if (N != NROW(cov_sample)) {
    rlang::abort("Number of assets in mean must match number of assets in covariance matrix.")
  }
  if (N != vctrs::vec_size(mean_prior)) {
    rlang::abort("Number of assets in mean must match number of assets in mean_prior.")
  }
  if (NROW(cov_sample) != NROW(cov_prior)) {
    rlang::abort("Number of assets in sample covariance must match number of assets in prior covariance matrix.")
  }
  if (N < 2) {
    rlang::abort("Requires a minimum of two assets to perform optimization.")
  }
  if (confidence_in_mean < 0 & confidence_in_cov < 0) {
    rlang::abort("Confidence in prior must be greater than 0.")
  }


  # A larger value of nu_prior corresponds to little uncertainty about the view on inverse of Sigma, and thus Sigma
  confidenceInSample    <- sample_size # typically the number of observations on which the mean_sample and cov_sample is based on
  confidenceInMeanPrior <- sample_size * confidence_in_mean
  confidenceInCovPrior  <- sample_size * confidence_in_cov
  # blend prior and the sample data to construct posterior
  time_post <- confidenceInSample + confidenceInMeanPrior
  nu_post   <- confidenceInSample + confidenceInCovPrior
  mean_post <- 1 / time_post * (mean_sample * confidenceInSample + mean_prior * confidenceInMeanPrior)
  cov_post  <- 1 / nu_post * (cov_sample * confidenceInSample + cov_prior * confidenceInCovPrior + (mean_sample - mean_prior) %*% t((mean_sample - mean_prior)) / (1 / confidenceInSample + 1 / confidenceInMeanPrior))

  vctrs::new_list_of(
    x = list(mean_post = mean_post, cov_post = cov_post, time_post = time_post, nu_post = nu_post),
    ptype = double(),
    class = "niw_posterior"
  )

  # TODO: Test expectations
  # Test 1: If relative confidence in prior is 0, then returns mean_sample and cov_sample
  # Test 2: If relative confidence in prior is 1, and sampleSize = 0 then returns mean_prior and cov_prior
  # Test 3: As the number of sample size observations increase, the posterior mean and covariance shrinks toward mean_sample and cov_sample

}
