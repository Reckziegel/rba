# Mean-Variance Frontier
#
# Computes the mean-variance efficient frontier based on the location and dispersion
# parameters.
#
# @param points A \code{integer} with the number of portfolios to generate
# along efficient frontier.
# @param cov A \code{matrix} with the covariance matrix of asset returns.
# @param mu  A \code{double} with the expected returns.
# @param longonly A \code{boolean}. If true, weights are constrained to be non-negative.
#
# @return A \code{list} of length 3 with the `return`, `volatility` and `weights`
# of the efficient frontier.
# @export
#
# @examples
# x <- diff(log(EuStockMarkets))
#
# efficient_frontier(
#   points    = 50,
#   cov       = cov(x),
#   mu        = colMeans(x),
#   long_only = FALSE
# )
# efficient_frontier <- function(points, cov, mu, long_only = FALSE) {
#
#   # setup quadratic program
#   N <- nrow(cov)
#   firstDegree <- matrix(0, nrow = N, ncol = 1)
#   secondDegree <- cov
#   Aeq <- matrix(1, nrow = 1, ncol = N)
#   beq <- 1
#
#   if (!long_only) {
#
#     Aqp <- t(Aeq)
#     bqp <- beq
#
#   } else {
#
#     A   <- diag(1, N, N)
#     b   <- matrix(0, nrow = N , ncol = 1)
#     Aqp <- t(rbind(Aeq,A))
#     bqp <- c(beq, b)
#
#   }
#
#   # determine return of minimum-risk portfolio
#   minVolWeights <- quadprog::solve.QP(Dmat = secondDegree, dvec = firstDegree, Amat = Aqp, bvec = bqp, meq = length(beq))$solution
#   minVolRet <- minVolWeights %*% mu
#
#   # determine return of maximum-return portfolio
#   maxRet <- max(mu)
#
#   # slice efficient frontier in 'discretizations' number of equally thick horizontal sectors in the upper branch only
#   step <- c(maxRet - minVolRet) / (points - 1)
#   targetReturns <- seq(as.vector(minVolRet), maxRet, step)
#
#   # compute the compositions and risk-return coordinates of the optimal allocations relative to each slice
#
#   # start with min vol portfolio
#   weights <- as.double(minVolWeights)
#   volatility <- sqrt(weights %*% cov %*% weights)
#   returns <- minVolRet
#
#   for (i in 2:(points - 1)) {
#
#     #  determine least risky portfolio for given expected return
#     beq <- c(1, targetReturns[i])
#
#     if (!long_only) {
#
#       Aqp <- t(rbind(Aeq, mu))
#       bqp <- beq
#
#     } else {
#
#       Aeq <- matrix(1, nrow = 1, ncol = N)
#       Aeq <- rbind(Aeq, t(mu))
#       Aqp <- t(rbind(Aeq, A))
#       bqp <- c(beq, b)
#
#     }
#
#     solvedWeights <- quadprog::solve.QP(Dmat = secondDegree, dvec = firstDegree, Amat = Aqp, bvec = bqp, meq = 1)$solution
#     weights    <- rbind(weights, solvedWeights)
#     volatility <- c(volatility, sqrt(solvedWeights %*% cov %*% solvedWeights))
#     returns    <- c(returns, solvedWeights %*% mu)
#
#   }
#
#   list(returns = return, volatility = volatility, weight = weights)
#
# }
