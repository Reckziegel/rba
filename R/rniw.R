#' Random Normal-Inverse Wishart
#'
#' Generates a multivaritate normal-inverse wishart with i.i.d. proprieties.
#'
#' @param mu A \code{double} with the location parameter.
#' @param t A \code{integer} with the number of observations.
#' @param sigma A \code{matrix} with the dispersion matrix.
#' @param nu A \code{double} with the degrees of freedom.
#' @param draws A \code{integer} with the numbers of simulations.
#'
#' @return A \code{list} of length 3.
#' @export
#'
#' @examples
#' x <- diff(log(EuStockMarkets))
#'
#' rniw(
#'   mu    = colMeans(x),
#'   t     = 52,
#'   sigma = cov(x),
#'   nu    = 52,
#'   draws = 5
#' )
rniw <- function(mu, t, sigma, nu, draws) {

  N <- vctrs::vec_size(mu)

  VecIndex <- NULL
  for (i in 1:N) {
    VecIndex <- c(VecIndex, (i - 1) * N + (i:N))
  }

  invSigma_0 <- solve(sigma) %*% diag(1, dim(sigma))
  Phi <- invSigma_0 / nu

  Mu       <- matrix(NA_real_, nrow = draws, ncol = N)
  Sigma    <- matrix(NA_real_, nrow = draws, ncol = vctrs::vec_size(VecIndex))
  InvSigma <- matrix(NA_real_, nrow = draws, ncol = vctrs::vec_size(VecIndex))

  for (j in 1:draws) {

    Inv_Sigma     <- array(rWishart(n = 1, df = nu, Sigma = Phi), dim = dim(Phi))
    InvSigma[j, ] <- Inv_Sigma[VecIndex]

    S          <- solve(Inv_Sigma) %*% diag(1, dim(Inv_Sigma))
    Sigma[j, ] <- S[VecIndex]

    M       <- mvtnorm::rmvnorm(1, mu, S / t) #nrow(Mu_0) * nrow(S / T_0)
    Mu[j, ] <- M

  }

  list(mu = Mu, sigma = Sigma, inverse_sigma = InvSigma)

}
