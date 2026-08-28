#' Draw a Bartlett decomposition factor
#'
#' @param n_assets Number of assets.
#' @param degrees_of_freedom Wishart degrees of freedom.
#'
#' @return A lower-triangular Bartlett factor.
#'
#' @keywords internal
#' @noRd
draw_bartlett_factor <- function(n_assets, degrees_of_freedom) {

  if (
    !is.numeric(n_assets) ||
    length(n_assets) != 1L ||
    is.na(n_assets) ||
    !is.finite(n_assets) ||
    n_assets < 1 ||
    n_assets %% 1 != 0
  ) {
    cli::cli_abort(
      "{.arg n_assets} must be a positive whole number."
    )
  }

  n_assets <- as.integer(n_assets)

  if (
    !is.numeric(degrees_of_freedom) ||
    length(degrees_of_freedom) != 1L ||
    is.na(degrees_of_freedom) ||
    !is.finite(degrees_of_freedom)
  ) {
    cli::cli_abort(
      "{.arg degrees_of_freedom} must be a finite numeric scalar."
    )
  }

  minimum_degrees_of_freedom <- n_assets - 1

  if (degrees_of_freedom <= minimum_degrees_of_freedom) {
    cli::cli_abort(c(
      "{.arg degrees_of_freedom} must be greater than {.val {minimum_degrees_of_freedom}}.",
      "i" = "Received {.val {degrees_of_freedom}} for {.val {n_assets}} assets."
    ))
  }

  factor <- matrix(0, nrow = n_assets, ncol = n_assets)

  diagonal_degrees_of_freedom <- degrees_of_freedom - seq_len(n_assets) + 1

  diag(factor) <- sqrt(stats::rchisq(n_assets, df = diagonal_degrees_of_freedom))
  lower_entries <- lower.tri(factor)
  factor[lower_entries] <- stats::rnorm(sum(lower_entries))
  factor

}


#' Draw an inverse-Wishart covariance factor
#'
#' @param reference_cholesky Lower Cholesky factor `L` satisfying
#'   `reference_covariance = L %*% t(L)`.
#' @param degrees_of_freedom Inverse-Wishart degrees of freedom.
#'
#' @return A matrix `F` such that `F %*% t(F)` is an inverse-Wishart draw.
#'
#' @keywords internal
#' @noRd
draw_inverse_wishart_factor <- function(reference_cholesky, degrees_of_freedom) {

  if (!is.matrix(reference_cholesky) || !is.numeric(reference_cholesky) || nrow(reference_cholesky) != ncol(reference_cholesky)) {
    cli::cli_abort(
      "{.arg reference_cholesky} must be a square numeric matrix."
    )
  }

  if (!all(is.finite(reference_cholesky))) {
    cli::cli_abort(
      "{.arg reference_cholesky} must contain only finite values."
    )
  }

  if (any(reference_cholesky[upper.tri(reference_cholesky)] != 0)) {
    cli::cli_abort(
      "{.arg reference_cholesky} must be lower-triangular."
    )
  }

  if (any(diag(reference_cholesky) <= 0)) {
    cli::cli_abort(
      "{.arg reference_cholesky} must have a strictly positive diagonal."
    )
  }

  n_assets <- nrow(reference_cholesky)
  bartlett_factor <- draw_bartlett_factor(n_assets = n_assets, degrees_of_freedom = degrees_of_freedom)
  solved_factor <- forwardsolve(bartlett_factor, t(reference_cholesky))
  sqrt(degrees_of_freedom) * t(solved_factor)

}

#' Draw from a normal-inverse-Wishart posterior
#'
#' @param posterior_mean Posterior mean vector.
#' @param mean_strength Posterior mean strength.
#' @param reference_cholesky Lower Cholesky factor of the posterior reference
#'   covariance.
#' @param covariance_strength Posterior covariance strength.
#'
#' @return A list containing one posterior draw of the mean vector and
#'   covariance matrix.
#'
#' @keywords internal
#' @noRd
draw_niw_posterior <- function(posterior_mean, mean_strength, reference_cholesky, covariance_strength) {

  if (
    !is.numeric(posterior_mean) ||
    length(posterior_mean) < 1L ||
    anyNA(posterior_mean) ||
    !all(is.finite(posterior_mean))
  ) {
    cli::cli_abort(
      "{.arg posterior_mean} must be a finite numeric vector."
    )
  }

  if (
    !is.numeric(mean_strength) ||
    length(mean_strength) != 1L ||
    is.na(mean_strength) ||
    !is.finite(mean_strength) ||
    mean_strength <= 0
  ) {
    cli::cli_abort(
      "{.arg mean_strength} must be a strictly positive finite numeric scalar."
    )
  }

  n_assets <- length(posterior_mean)

  if (!is.matrix(reference_cholesky) || nrow(reference_cholesky) != n_assets || ncol(reference_cholesky) != n_assets) {
    cli::cli_abort(
      paste0(
        "{.arg reference_cholesky} must be a {.val {n_assets}} x ",
        "{.val {n_assets}} matrix."
      )
    )
  }

  covariance_factor <- draw_inverse_wishart_factor(
    reference_cholesky = reference_cholesky,
    degrees_of_freedom = covariance_strength
  )

  covariance_draw <- tcrossprod(covariance_factor)

  standard_normal_draw <- stats::rnorm(n_assets)

  mean_draw <- posterior_mean +
    drop(covariance_factor %*% standard_normal_draw) /
    sqrt(mean_strength)

  asset_names <- names(posterior_mean)

  if (is.null(asset_names)) {
    asset_names <- rownames(reference_cholesky)
  }

  if (!is.null(asset_names)) {
    names(mean_draw) <- asset_names

    dimnames(covariance_draw) <- list(
      asset_names,
      asset_names
    )
  }

  list(mean = mean_draw, covariance = covariance_draw)

}

validate_n_draws <- function(n) {
  is_valid <- is.numeric(n) &&
    length(n) == 1L &&
    !is.na(n) &&
    is.finite(n) &&
    n >= 1 &&
    n <= .Machine$integer.max &&
    n %% 1 == 0

  if (!is_valid) {
    cli::cli_abort(
      "{.arg n} must be a positive whole number."
    )
  }

  as.integer(n)
}


validate_draw_seed <- function(seed) {
  if (is.null(seed)) {
    return(NULL)
  }

  is_valid <- is.numeric(seed) &&
    length(seed) == 1L &&
    !is.na(seed) &&
    is.finite(seed) &&
    seed >= 0 &&
    seed <= .Machine$integer.max &&
    seed %% 1 == 0

  if (!is_valid) {
    cli::cli_abort(
      "{.arg seed} must be `NULL` or a non-negative whole number."
    )
  }

  as.integer(seed)
}


with_preserved_seed <- function(seed, code) {
  if (is.null(seed)) {
    return(code())
  }

  global_environment <- globalenv()

  had_rng_state <- exists(
    ".Random.seed",
    envir = global_environment,
    inherits = FALSE
  )

  if (had_rng_state) {
    previous_rng_state <- get(
      ".Random.seed",
      envir = global_environment,
      inherits = FALSE
    )
  }

  on.exit(
    {
      if (had_rng_state) {
        assign(
          ".Random.seed",
          previous_rng_state,
          envir = global_environment
        )
      } else if (
        exists(
          ".Random.seed",
          envir = global_environment,
          inherits = FALSE
        )
      ) {
        rm(
          ".Random.seed",
          envir = global_environment
        )
      }
    },
    add = TRUE
  )

  set.seed(seed)

  code()
}


new_rba_posterior_draws <- function(
    mean,
    covariance,
    posterior,
    metadata
) {
  structure(
    list(
      mean = mean,
      covariance = covariance,
      posterior = posterior,
      metadata = metadata
    ),
    class = "rba_posterior_draws"
  )
}


#' Draw from the joint posterior distribution
#'
#' Generates direct Monte Carlo draws from the joint posterior distribution
#' of the mean vector and covariance matrix implied by an fitted
#' [rba_fit()] object.
#'
#' @param fit An object of class `rba_fit`, typically returned by [rba_fit()].
#' @param n A positive whole number giving the number of posterior draws.
#'   Defaults to `1000L`.
#' @param seed `NULL` or a non-negative whole number. If `NULL`, the current R
#'   random-number generator state is used normally. If supplied, the seed is
#'   applied locally to the simulation and the external RNG state is restored
#'   when the function returns.
#'
#' @details
#' `rba_posterior_draws()` samples directly from the conjugate
#' normal-inverse-Wishart posterior fitted by [rba_fit()]. It does not use
#' Markov chain Monte Carlo (MCMC), so concepts such as burn-in, thinning,
#' chains, convergence diagnostics, and effective sample size do not apply.
#'
#' Let the posterior parameters stored in `fit` be
#'
#' \deqn{
#'   \mu \mid \Sigma, \mathcal{D}
#'   \sim
#'   N\left(
#'     \mu_1,
#'     \frac{\Sigma}{T_1}
#'   \right)
#' }
#'
#' and
#'
#' \deqn{
#'   \Sigma^{-1} \mid \mathcal{D}
#'   \sim
#'   W_N\left(
#'     \nu_1,
#'     \frac{\Sigma_1^{-1}}{\nu_1}
#'   \right).
#' }
#'
#' Each simulation is a **joint draw**. The covariance matrix is sampled first,
#'
#' \deqn{
#'   \Sigma^{(j)}
#'   \sim
#'   p(\Sigma \mid \mathcal{D}),
#' }
#'
#' followed by a conditional draw of the mean,
#'
#' \deqn{
#'   \mu^{(j)} \mid \Sigma^{(j)}
#'   \sim
#'   N\left(
#'     \mu_1,
#'     \frac{\Sigma^{(j)}}{T_1}
#'   \right).
#' }
#'
#' Sampling the two parameters in this order preserves the dependence structure
#' of the joint normal-inverse-Wishart posterior. In particular, the function
#' does not generate `mu` and `Sigma` independently from their marginal
#' distributions.
#'
#' @section Inverse-Wishart sampling:
#'
#' Covariance draws are generated using the Bartlett decomposition together
#' with Cholesky factorization and triangular solves. This avoids explicitly
#' computing either `solve(Sigma_1)` or the inverse of a simulated Wishart
#' matrix.
#'
#' If
#'
#' \deqn{
#'   \Sigma_1 = L L^\prime
#' }
#'
#' and `A` is a lower-triangular Bartlett factor for `nu_1` degrees of freedom,
#' the function constructs
#'
#' \deqn{
#'   F
#'   =
#'   \sqrt{\nu_1}
#'   L A^{-\prime},
#' }
#'
#' so that
#'
#' \deqn{
#'   \Sigma^{(j)} = F F^\prime.
#' }
#'
#' The same factor `F` is reused to generate the conditional mean draw,
#'
#' \deqn{
#'   \mu^{(j)}
#'   =
#'   \mu_1
#'   +
#'   \frac{F z}{\sqrt{T_1}},
#'   \qquad
#'   z \sim N(0, I).
#' }
#'
#' This avoids an additional Cholesky decomposition of every simulated
#' covariance matrix.
#'
#' @section Posterior covariance parameter:
#'
#' The `covariance` component stored in the posterior is the
#' **reference covariance** `Sigma_1` of the package's inverse-Wishart
#' parameterization. It should not in general be interpreted as
#' `E[Sigma | D]`.
#'
#' Under the parameterization used by `rba`,
#'
#' \deqn{
#'   E[\Sigma^{-1} \mid \mathcal{D}]
#'   =
#'   \Sigma_1^{-1}.
#' }
#'
#' When `nu_1 > N + 1`, the posterior expectation of the covariance matrix
#' exists and is
#'
#' \deqn{
#'   E[\Sigma \mid \mathcal{D}]
#'   =
#'   \frac{\nu_1}{\nu_1 - N - 1}
#'   \Sigma_1.
#' }
#'
#' The distinction is important because a valid inverse-Wishart posterior does
#' not require this expectation to exist.
#'
#' @section Degrees of freedom:
#'
#' The sampler requires only the condition for a proper Wishart /
#' inverse-Wishart distribution,
#'
#' \deqn{
#'   \nu_1 > N - 1.
#' }
#'
#' The degrees of freedom need not be integers. This matters in `rba` because
#' posterior strengths are obtained from prior weights and may therefore be
#' non-integer.
#'
#' Consequently, sampling remains valid when
#'
#' \deqn{
#'   N - 1 < \nu_1 \leq N + 1,
#' }
#'
#' even though `E[Sigma | D]` does not exist in that region.
#'
#' @section Random-number generation:
#'
#' With `seed = NULL`, the function uses and advances the current R RNG state
#' in the usual way.
#'
#' When `seed` is supplied, it is used locally. Repeated calls with the same
#' fitted object, number of draws, and seed therefore return identical results,
#' while the RNG state outside the call is preserved.
#'
#' @return
#' An object of class `rba_posterior_draws`, containing:
#'
#' \describe{
#'   \item{`mean`}{
#'     A numeric matrix with `n` rows and `N` columns. Each row contains one
#'     posterior draw of the mean vector. Column names preserve the asset names
#'     and ordering from `fit`.
#'   }
#'   \item{`covariance`}{
#'     A numeric array with dimensions `N x N x n`. The slice
#'     `covariance[, , j]` contains the covariance matrix associated with the
#'     `j`-th joint posterior draw. The first two dimensions preserve the asset
#'     names and ordering from `fit`.
#'   }
#'   \item{`posterior`}{
#'     A compact copy of the posterior parameters used for simulation:
#'     `mean`, `mean_strength`, `covariance`, and `covariance_strength`.
#'   }
#'   \item{`metadata`}{
#'     Simulation metadata including the number of draws, number of assets,
#'     posterior distribution, sampler, and seed.
#'   }
#' }
#'
#' @seealso
#' [rba_fit()], [rba_diagnostics()]
#'
#' @examples
#' asset_names <- c(
#'   "asset_a",
#'   "asset_b"
#' )
#'
#' returns <- matrix(
#'   c(
#'     0.01,  0.02,
#'    -0.02,  0.01,
#'     0.03, -0.01,
#'     0.02,  0.04,
#'    -0.01,  0.02
#'   ),
#'   ncol = 2,
#'   byrow = TRUE,
#'   dimnames = list(
#'     NULL,
#'     asset_names
#'   )
#' )
#'
#' prior_covariance <- matrix(
#'   c(
#'     0.04, 0.01,
#'     0.01, 0.05
#'   ),
#'   nrow = 2,
#'   dimnames = list(
#'     asset_names,
#'     asset_names
#'   )
#' )
#'
#' prior <- rba_prior(
#'   mean = stats::setNames(
#'     c(0.01, 0.02),
#'     asset_names
#'   ),
#'   covariance = prior_covariance,
#'   mean_weight = 0.5,
#'   covariance_weight = 0.5
#' )
#'
#' fit <- rba_fit(
#'   returns = returns,
#'   prior = prior
#' )
#'
#' draws <- rba_posterior_draws(
#'   fit,
#'   n = 100,
#'   seed = 123
#' )
#'
#' draws
#'
#' draws$mean[1:5, ]
#' draws$covariance[, , 1]
#'
#' summary(draws)
#'
#' @export
rba_posterior_draws <- function(fit, n = 1000L, seed = NULL) {

  if (!inherits(fit, "rba_fit")) {
    cli::cli_abort(
      "{.arg fit} must be an {.cls rba_fit} object."
    )
  }

  n <- validate_n_draws(n)
  seed <- validate_draw_seed(seed)

  posterior_mean       <- fit$posterior$mean
  mean_strength        <- fit$posterior$mean_strength
  reference_covariance <- fit$posterior$covariance
  covariance_strength  <- fit$posterior$covariance_strength

  n_assets <- length(posterior_mean)
  asset_names <- names(posterior_mean)

  if (is.null(asset_names)) {
    asset_names <- rownames(reference_covariance)
  }

  # try-error
  reference_cholesky <- tryCatch(

    t(chol(reference_covariance)),

    error = function(cnd) {
      cli::cli_abort(c(
        "Posterior reference covariance could not be factorized.",
        "i" = paste0(
          "A valid {.cls rba_fit} should contain a positive-definite ",
          "posterior reference covariance."
        )
      ))
    }

  )

  draws <- with_preserved_seed(

    seed = seed,
    code = function() {

      mean_draws <- matrix(NA_real_, nrow = n, ncol = n_assets, dimnames = list(NULL, asset_names))

      covariance_draws <- array(
        NA_real_,
        dim = c(n_assets, n_assets, n),
        dimnames = list(asset_names, asset_names, NULL)
      )

      for (draw_index in seq_len(n)) {

        draw <- draw_niw_posterior(
          posterior_mean = posterior_mean,
          mean_strength = mean_strength,
          reference_cholesky = reference_cholesky,
          covariance_strength = covariance_strength
        )

        mean_draws[draw_index, ] <- draw$mean
        covariance_draws[, , draw_index] <- draw$covariance

      }

      list(mean = mean_draws, covariance = covariance_draws)

    }

  )

  posterior_parameters <- list(
    mean = posterior_mean,
    mean_strength = mean_strength,
    covariance = reference_covariance,
    covariance_strength = covariance_strength
  )

  metadata <- list(
    n_draws = n,
    n_assets = n_assets,
    distribution = "normal_inverse_wishart",
    sampler = "bartlett",
    seed = seed
  )

  new_rba_posterior_draws(
    mean = draws$mean,
    covariance = draws$covariance,
    posterior = posterior_parameters,
    metadata = metadata
  )
}

format_draw_count <- function(x) {
  format(
    x,
    big.mark = ",",
    scientific = FALSE,
    trim = TRUE
  )
}


#' @export
print.rba_posterior_draws <- function(
    x,
    ...
) {
  n_draws <- x$metadata$n_draws
  n_assets <- x$metadata$n_assets

  formatted_n_draws <- format_draw_count(
    n_draws
  )

  formatted_n_assets <- format_draw_count(
    n_assets
  )

  cli::cli_text(
    "{.cls rba_posterior_draws}"
  )

  cli::cli_text("")

  cli::cli_text(
    "Draws:        {formatted_n_draws}"
  )

  cli::cli_text(
    "Assets:       {formatted_n_assets}"
  )

  cli::cli_text(
    "Distribution: normal-inverse-Wishart"
  )

  cli::cli_text(
    "Sampler:      Bartlett"
  )

  cli::cli_text("")

  cli::cli_text(
    "{.strong Components}"
  )

  cli::cli_text(
    "  Mean:        {formatted_n_draws} x {formatted_n_assets}"
  )

  cli::cli_text(
    paste0(
      "  Covariance:  ",
      formatted_n_assets,
      " x ",
      formatted_n_assets,
      " x ",
      formatted_n_draws
    )
  )

  invisible(x)
}


posterior_moment_availability <- function(
    covariance_strength,
    n_assets
) {
  tibble::tibble(
    quantity = c(
      "E[Sigma^(-1)]",
      "E[mu]",
      "Cov(mu)",
      "E[Sigma]",
      "Var(Sigma)"
    ),
    available = c(
      covariance_strength > n_assets - 1,
      covariance_strength > n_assets,
      covariance_strength > n_assets + 1,
      covariance_strength > n_assets + 1,
      covariance_strength > n_assets + 3
    ),
    condition = c(
      "nu > N - 1",
      "nu > N",
      "nu > N + 1",
      "nu > N + 1",
      "nu > N + 3"
    )
  )
}


new_summary_rba_posterior_draws <- function(
    posterior,
    moments,
    simulation
) {
  structure(
    list(
      posterior = posterior,
      moments = moments,
      simulation = simulation
    ),
    class = "summary_rba_posterior_draws"
  )
}


#' @export
summary.rba_posterior_draws <- function(
    object,
    ...
) {
  covariance_strength <-
    object$posterior$covariance_strength

  n_assets <- object$metadata$n_assets

  posterior <- list(
    mean_strength = object$posterior$mean_strength,
    covariance_strength = covariance_strength,
    n_assets = n_assets
  )

  moments <- posterior_moment_availability(
    covariance_strength = covariance_strength,
    n_assets = n_assets
  )

  simulation <- list(
    n_draws = object$metadata$n_draws,
    seed = object$metadata$seed,
    sampler = object$metadata$sampler
  )

  new_summary_rba_posterior_draws(
    posterior = posterior,
    moments = moments,
    simulation = simulation
  )
}


#' @export
print.summary_rba_posterior_draws <- function(
    x,
    ...
) {
  posterior <- x$posterior
  simulation <- x$simulation

  formatted_n_draws <- format_draw_count(
    simulation$n_draws
  )

  formatted_n_assets <- format_draw_count(
    posterior$n_assets
  )

  formatted_mean_strength <- format(
    posterior$mean_strength,
    digits = 6,
    trim = TRUE
  )

  formatted_covariance_strength <- format(
    posterior$covariance_strength,
    digits = 6,
    trim = TRUE
  )

  cli::cli_text(
    "{.cls summary_rba_posterior_draws}"
  )

  cli::cli_text("")

  cli::cli_text(
    "{.strong Posterior}"
  )

  cli::cli_text(
    "  Assets:               {formatted_n_assets}"
  )

  cli::cli_text(
    "  Mean strength:        {formatted_mean_strength}"
  )

  cli::cli_text(
    "  Covariance strength:  {formatted_covariance_strength}"
  )

  cli::cli_text("")

  cli::cli_text(
    "{.strong Moment availability}"
  )

  for (row_index in seq_len(nrow(x$moments))) {
    moment <- x$moments[row_index, ]

    status <- if (moment$available) {
      "available"
    } else {
      "unavailable"
    }

    cli::cli_text(
      "  {moment$quantity}: {status} ({moment$condition})"
    )
  }

  cli::cli_text("")

  cli::cli_text(
    "{.strong Simulation}"
  )

  cli::cli_text(
    "  Draws:    {formatted_n_draws}"
  )

  cli::cli_text(
    "  Sampler:  Bartlett"
  )

  if (is.null(simulation$seed)) {
    cli::cli_text(
      "  Seed:     current RNG state"
    )
  } else {
    cli::cli_text(
      "  Seed:     {simulation$seed}"
    )
  }

  invisible(x)
}
