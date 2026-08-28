#' Extract diagnostics from an RBA fit
#'
#' Extracts the statistical diagnostics associated with an `rba_fit` object.
#'
#' @param x An object of class `rba_fit`.
#'
#' @return An object of class `rba_diagnostics`.
#'
#' @details
#' `rba_diagnostics()` provides the public interface for inspecting the
#' statistical diagnostics generated during [rba_fit()].
#'
#' The returned object currently contains diagnostics for:
#'
#' - marginal distribution shape;
#' - multivariate distribution adequacy;
#' - temporal dependence in returns and squared returns;
#' - sample and posterior covariance conditioning.
#'
#' Use `summary()` on the returned object for a more detailed overview.
#'
#' @examples
#' returns <- matrix(
#'   c(
#'     0.01, 0.02,
#'     0.03, 0.01,
#'     0.02, 0.04,
#'     0.05, 0.03
#'   ),
#'   nrow = 4,
#'   byrow = TRUE,
#'   dimnames = list(
#'     NULL,
#'     c("asset_a", "asset_b")
#'   )
#' )
#'
#' prior_covariance <- matrix(
#'   c(
#'     0.04, 0.01,
#'     0.01, 0.09
#'   ),
#'   nrow = 2,
#'   byrow = TRUE,
#'   dimnames = list(
#'     c("asset_a", "asset_b"),
#'     c("asset_a", "asset_b")
#'   )
#' )
#'
#' prior <- rba_prior(
#'   mean = c(
#'     asset_a = 0.02,
#'     asset_b = 0.01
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
#' diagnostics <- rba_diagnostics(fit)
#'
#' diagnostics
#' summary(diagnostics)
#'
#' @export
rba_diagnostics <- function(x) {
  if (!inherits(x, "rba_fit")) {
    cli::cli_abort(
      "{.arg x} must be an {.cls rba_fit} object."
    )
  }

  x$diagnostics
}


validate_diagnostic_covariance <- function(covariance) {
  if (!is.matrix(covariance) || !is.numeric(covariance)) {
    cli::cli_abort(
      "{.arg covariance} must be a numeric matrix."
    )
  }

  if (nrow(covariance) != ncol(covariance)) {
    cli::cli_abort(
      "{.arg covariance} must be a square matrix."
    )
  }

  if (nrow(covariance) == 0L) {
    cli::cli_abort(
      "{.arg covariance} must contain at least one asset."
    )
  }

  if (!all(is.finite(covariance))) {
    cli::cli_abort(
      "{.arg covariance} must contain only finite values."
    )
  }

  scale <- max(
    1,
    max(abs(covariance))
  )

  symmetry_tolerance <- sqrt(
    .Machine$double.eps
  ) * scale

  symmetry_error <- max(
    abs(covariance - t(covariance))
  )

  if (symmetry_error > symmetry_tolerance) {
    cli::cli_abort(
      "{.arg covariance} must be symmetric."
    )
  }

  invisible(covariance)
}


compute_covariance_conditioning <- function(
    covariance,
    n_obs
) {
  validate_diagnostic_covariance(
    covariance
  )

  n_obs <- validate_n_obs(
    n_obs
  )

  n_assets <- ncol(
    covariance
  )

  eigenvalues <- eigen(
    covariance,
    symmetric = TRUE,
    only.values = TRUE
  )$values

  min_eigenvalue <- min(
    eigenvalues
  )

  max_eigenvalue <- max(
    eigenvalues
  )

  spectral_scale <- max(
    abs(eigenvalues)
  )

  if (spectral_scale == 0) {
    eigen_tolerance <- 0
    numerical_rank <- 0L
  } else {
    eigen_tolerance <- sqrt(
      .Machine$double.eps
    ) * spectral_scale

    numerical_rank <- sum(
      abs(eigenvalues) > eigen_tolerance
    )
  }

  numerical_rank <- as.integer(
    numerical_rank
  )

  positive_semidefinite <- min_eigenvalue >=
    -eigen_tolerance

  positive_definite <- spectral_scale > 0 &&
    min_eigenvalue > eigen_tolerance

  condition_number <- if (positive_definite) {
    max_eigenvalue / min_eigenvalue
  } else {
    Inf
  }

  tibble::tibble(
    n_obs = n_obs,
    n_assets = n_assets,
    observations_per_asset = n_obs / n_assets,
    rank = numerical_rank,
    rank_deficiency = n_assets - numerical_rank,
    full_rank = numerical_rank == n_assets,
    positive_semidefinite = positive_semidefinite,
    positive_definite = positive_definite,
    min_eigenvalue = min_eigenvalue,
    max_eigenvalue = max_eigenvalue,
    condition_number = condition_number
  )
}


compute_fit_covariance_conditioning <- function(
    sample,
    posterior
) {
  sample_diagnostics <- compute_covariance_conditioning(
    covariance = sample$covariance,
    n_obs = sample$n_obs
  )

  posterior_diagnostics <- compute_covariance_conditioning(
    covariance = posterior$covariance,
    n_obs = sample$n_obs
  )

  sample_diagnostics$source <- "sample"
  posterior_diagnostics$source <- "posterior"

  diagnostics <- rbind(
    sample_diagnostics,
    posterior_diagnostics
  )

  diagnostics <- diagnostics[
    ,
    c(
      "source",
      setdiff(
        names(diagnostics),
        "source"
      )
    )
  ]

  tibble::as_tibble(
    diagnostics
  )
}


compute_marginal_distribution <- function(returns) {
  returns <- as_returns_matrix(
    returns
  )

  n_assets <- ncol(
    returns
  )

  asset_names <- colnames(
    returns
  )

  if (is.null(asset_names)) {
    asset_names <- paste0(
      "asset_",
      seq_len(n_assets)
    )
  }

  diagnostics <- lapply(
    seq_len(n_assets),
    function(asset_index) {
      compute_asset_marginal_distribution(
        x = returns[, asset_index],
        asset = asset_names[[asset_index]]
      )
    }
  )

  dplyr::bind_rows(
    diagnostics
  )
}


compute_asset_marginal_distribution <- function(
    x,
    asset
) {
  n_obs <- length(
    x
  )

  sample_mean <- mean(
    x
  )

  centered <- x - sample_mean

  second_moment <- mean(
    centered^2
  )

  if (second_moment <= 0) {
    return(
      tibble::tibble(
        asset = asset,
        n_obs = n_obs,
        mean = sample_mean,
        volatility = 0,
        skewness = NA_real_,
        excess_kurtosis = NA_real_,
        max_abs_z = NA_real_,
        n_extreme_3sd = NA_integer_,
        extreme_share_3sd = NA_real_
      )
    )
  }

  volatility <- sqrt(
    second_moment
  )

  third_moment <- mean(
    centered^3
  )

  fourth_moment <- mean(
    centered^4
  )

  skewness <- third_moment /
    second_moment^(3 / 2)

  excess_kurtosis <- fourth_moment /
    second_moment^2 - 3

  standardized <- centered /
    volatility

  abs_standardized <- abs(
    standardized
  )

  n_extreme_3sd <- sum(
    abs_standardized > 3
  )

  tibble::tibble(
    asset = asset,
    n_obs = n_obs,
    mean = sample_mean,
    volatility = volatility,
    skewness = skewness,
    excess_kurtosis = excess_kurtosis,
    max_abs_z = max(abs_standardized),
    n_extreme_3sd = as.integer(n_extreme_3sd),
    extreme_share_3sd = n_extreme_3sd / n_obs
  )
}


compute_rba_diagnostics <- function(
    data,
    sample,
    posterior
) {
  structure(
    list(
      marginal_distribution = compute_marginal_distribution(
        data
      ),
      multivariate_distribution = compute_multivariate_distribution(
        returns = data,
        sample = sample
      ),
      temporal_dependence = compute_temporal_dependence(
        returns = data
      ),
      covariance_conditioning = compute_fit_covariance_conditioning(
        sample = sample,
        posterior = posterior
      )
    ),
    class = c(
      "rba_diagnostics",
      "list"
    )
  )
}
