validate_n_obs <- function(n_obs) {

  is_valid <- is.numeric(n_obs) &&
    length(n_obs) == 1L &&
    !is.na(n_obs) &&
    is.finite(n_obs) &&
    n_obs >= 1 &&
    n_obs == floor(n_obs)

  if (!is_valid) {
    cli::cli_abort(
      "{.arg n_obs} must be a positive integer."
    )
  }

  as.integer(n_obs)
}


resolve_niw_prior <- function(prior, n_obs) {

  if (!inherits(prior, "rba_prior")) {
    cli::cli_abort(
      "{.arg prior} must be an {.cls rba_prior} object."
    )
  }

  n_obs <- validate_n_obs(n_obs)
  n_assets <- length(prior$mean)

  mean_strength <- prior_weight_to_strength(
    weight = prior$mean_weight,
    n_obs = n_obs
  )

  covariance_strength <- prior_weight_to_strength(
    weight = prior$covariance_weight,
    n_obs = n_obs
  )

  if (!is.finite(mean_strength) || !is.finite(covariance_strength)) {
    cli::cli_abort(
      paste(
        "Prior weights are too close to 1 to produce finite",
        "Normal-Inverse-Wishart strengths."
      )
    )
  }

  covariance_lower_bound <- n_assets - 1

  if (covariance_strength <= covariance_lower_bound) {
    minimum_weight <- covariance_lower_bound /
      (n_obs + covariance_lower_bound)

    cli::cli_abort(c(
      "Covariance prior weight is too small for a valid Wishart prior.",
      "i" = paste0(
        "With ",
        n_assets,
        " assets and ",
        n_obs,
        " observations, `covariance_weight` must be greater than ",
        format_prior_weight(minimum_weight),
        "."
      ),
      "x" = paste0(
        "Current value: ",
        format_prior_weight(prior$covariance_weight),
        "."
      )
    ))
  }

  list(
    mean = prior$mean,
    covariance = prior$covariance,
    mean_strength = mean_strength,
    covariance_strength = covariance_strength
  )
}


validate_niw_sample_dimensions <- function(sample_mean, sample_covariance, prior) {

  n_assets <- length(prior$mean)

  if (length(sample_mean) != n_assets) {
    cli::cli_abort(c(
      "{.arg sample_mean} has incompatible length.",
      "i" = "Expected {n_assets} values.",
      "x" = "Received {length(sample_mean)} values."
    ))
  }

  expected_dimension <- c(n_assets, n_assets)

  if (
    !is.matrix(sample_covariance) ||
    !identical(dim(sample_covariance), expected_dimension)
  ) {
    cli::cli_abort(
      paste0(
        "{.arg sample_covariance} must be a ",
        n_assets,
        " x ",
        n_assets,
        " matrix."
      )
    )
  }

  prior_names <- names(prior$mean)
  sample_names <- names(sample_mean)

  if (!is.null(prior_names) && !is.null(sample_names) && !identical(prior_names, sample_names)) {

    cli::cli_abort(c(
      "Asset names in the sample and prior are inconsistent.",
      "i" = "They must contain the same names in the same order."
    ))

  }

  invisible(NULL)
}


compute_niw_posterior <- function(sample_mean, sample_covariance, n_obs, prior) {

  n_obs <- validate_n_obs(n_obs)

  validate_niw_sample_dimensions(
    sample_mean = sample_mean,
    sample_covariance = sample_covariance,
    prior = prior
  )

  resolved_prior <- resolve_niw_prior(
    prior = prior,
    n_obs = n_obs
  )

  mean_strength <- resolved_prior$mean_strength + n_obs

  posterior_mean <- (
    resolved_prior$mean_strength * resolved_prior$mean +
      n_obs * sample_mean
  ) / mean_strength

  covariance_strength <- resolved_prior$covariance_strength +
    n_obs

  mean_difference <- resolved_prior$mean - sample_mean

  mean_adjustment_scale <- (
    n_obs * resolved_prior$mean_strength
  ) / mean_strength

  mean_adjustment <- mean_adjustment_scale *
    tcrossprod(mean_difference)

  posterior_covariance <- (
    resolved_prior$covariance_strength * resolved_prior$covariance +
      n_obs * sample_covariance +
      mean_adjustment
  ) / covariance_strength

  asset_names <- names(resolved_prior$mean)

  if (is.null(asset_names)) {
    asset_names <- names(sample_mean)
  }

  if (!is.null(asset_names)) {
    names(posterior_mean) <- asset_names

    dimnames(posterior_covariance) <- list(
      asset_names,
      asset_names
    )
  }

  list(
    mean_strength = mean_strength,
    mean = posterior_mean,
    covariance_strength = covariance_strength,
    covariance = posterior_covariance
  )
}
