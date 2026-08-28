#' Robust Bayesian Allocation
#'
#' Construct a collection of portfolios along the Bayesian mean-variance efficient frontier
#' where each portfolio is equally distanced in return space. The function also returns the most robust
#' portfolio along the Bayesian efficient frontier
#'
#' @param posterior A \code{list} of the `niw_posterior` class.
#' @param riskAversionMu A \code{double} between 0 and 1 with the risk aversion coefficient for mu.
#' @param riskAversionSigma  A \code{double} between 0 and 1 with the risk aversion coefficient for sigma.
#' @param discretizations A \code{integer} with the number of portfolios to generate along efficient frontier.
#' @param long_only A \code{boolean} suggesting whether or not assets can be shorted.
#' @param volatility A \code{double} with the maximum allowed volatility in the robust portfolio.
#'
#' @return A \code{list} of length 4.
#' @export
#'
#' @examples
#' #
rba <- function(mean_post, cov_post, nu_post, time_post, riskAversionMu = .1, riskAversionSigma = .1, discretizations = 10, long_only = FALSE, volatility) {

  # parameter checks
  assertthat::assert_that(assertthat::is.flag(long_only))
  N <- vctrs::vec_size(mean_post)
  if (N < 2) {
    rlang::abort("Requires a minimum of two assets to perform optimization")
  }
  if (discretizations < 1) {
    rlang::abort("Number of discretizations must be an integer greater than 1.")
  }
  if (volatility < 0) {
    rlang::abort("Volatility cannot be negative.")
  }
  if (nu_post <= 2) {
    rlang::abort("`nu_post` must be greater than 2 otherwise g_m is undefined.")
  }
  if (riskAversionMu < 0) {
    rlang::abort("`riskAversionMu` must be positive.")
  }
  if (riskAversionSigma < 0) {
    rlang::abort("`riskAversionSigma` must be positive.")
  }

  # construct Bayesian efficient frontier
  bayesianFrontier <- efficient_frontier(discretizations, cov_post, mean_post, longonly = long_only)

  # measure gamma-m and gamma-s to identify which portfolios along the frontier are robust
  quantileMeanSquared <- stats::qchisq(riskAversionMu , N) # formula 6

  g_m <- sqrt(quantileMeanSquared / time_post * nu_post / (nu_post - 2)) # formula 20

  quantileCovSquared <- stats::qchisq(riskAversionSigma, N * (N + 1) / 2) # formula 7
  g_s <- volatility / (nu_post / (nu_post + N + 1) + sqrt(2 * nu_post * nu_post * quantileCovSquared / ((nu_post + N + 1) ^ 3))) # formula 21

  # initialize parameters
  target <- NULL

  # for each of the portfolios along the efficient Bayesian frontier identify the most robust portfolio
  for (k in 1:(discretizations - 1)) {

    weightsBay <- bayesianFrontier[["weights"]][k , ]

    if (weightsBay %*% cov_post %*% weightsBay <= g_s) { # Constraint on formula 19

      target <- c(target, weightsBay %*% mean_post - g_m * sqrt(weightsBay %*% cov_post %*% weightsBay)) # formula 19

    } else {

      # if the Bayesian efficient portfolio does not satisfy the constraint we assign a large negative value (we will reject these portfolios in the next step)
      target <- c(target , -999999999)

    }

  }

  maxTarget <- max(target)
  if (maxTarget == -999999999) {
    rlang::abort("No robust portfolio found within credibility set. Try increasing volatility or adjusting risk aversion parameters.")
  }

  # identify most robust Bayesian portfolio
  maxIndex <- which(target == maxTarget, arr.ind = TRUE)
  if (vctrs::vec_size(maxIndex) > 1) {
    rlang::abort("The number of robust portfolios identified is greater than 1. Debug.")
  }

  # identify Robust portfolio as a subset of Bayesian frontier
  robustPortfolio <- list(returns    = bayesianFrontier[["returns"]][maxIndex],
                          volatility = bayesianFrontier[["volatility"]][maxIndex],
                          weights    = bayesianFrontier[["weights"]][maxIndex , ])

  list(bayesianFrontier = bayesianFrontier, robustPortfolio = robustPortfolio, g_m = g_m, g_s = g_s)

}
