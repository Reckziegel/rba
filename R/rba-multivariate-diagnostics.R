validate_multivariate_tail_cutoff <- function(tail_cutoff) {
  is_valid <- is.numeric(tail_cutoff) &&
    length(tail_cutoff) == 1L &&
    !is.na(tail_cutoff) &&
    is.finite(tail_cutoff) &&
    tail_cutoff > 0 &&
    tail_cutoff < 1

  if (!is_valid) {
    cli::cli_abort(
      "{.arg tail_cutoff} must be a finite numeric scalar strictly between 0 and 1."
    )
  }

  as.numeric(tail_cutoff)
}


validate_multivariate_sample <- function(returns, sample) {
  required_fields <- c(
    "n_obs",
    "n_assets",
    "mean",
    "covariance"
  )

  if (!is.list(sample)) {
    cli::cli_abort(
      "{.arg sample} must be a list of sample statistics."
    )
  }

  missing_fields <- setdiff(
    required_fields,
    names(sample)
  )

  if (length(missing_fields) > 0L) {
    cli::cli_abort(c(
      "{.arg sample} is missing required statistics.",
      "x" = paste0(
        "Missing: ",
        paste(missing_fields, collapse = ", "),
        "."
      )
    ))
  }

  n_obs <- nrow(returns)
  n_assets <- ncol(returns)

  if (!identical(sample$n_obs, n_obs)) {
    cli::cli_abort(c(
      "{.arg sample} and {.arg returns} contain different numbers of observations.",
      "i" = "Returns: {n_obs} observations.",
      "x" = "Sample: {sample$n_obs} observations."
    ))
  }

  if (!identical(sample$n_assets, n_assets)) {
    cli::cli_abort(c(
      "{.arg sample} and {.arg returns} contain different numbers of assets.",
      "i" = "Returns: {n_assets} assets.",
      "x" = "Sample: {sample$n_assets} assets."
    ))
  }

  if (length(sample$mean) != n_assets) {
    cli::cli_abort(
      "{.arg sample$mean} has incompatible length."
    )
  }

  expected_dimension <- c(
    n_assets,
    n_assets
  )

  if (
    !is.matrix(sample$covariance) ||
    !identical(
      dim(sample$covariance),
      expected_dimension
    )
  ) {
    cli::cli_abort(
      paste0(
        "{.arg sample$covariance} must be a ",
        n_assets,
        " x ",
        n_assets,
        " matrix."
      )
    )
  }

  if (!all(is.finite(sample$mean))) {
    cli::cli_abort(
      "{.arg sample$mean} must contain only finite values."
    )
  }

  if (!all(is.finite(sample$covariance))) {
    cli::cli_abort(
      "{.arg sample$covariance} must contain only finite values."
    )
  }

  data_names <- colnames(returns)
  sample_names <- names(sample$mean)

  if (
    !is.null(data_names) &&
    !is.null(sample_names) &&
    !identical(data_names, sample_names)
  ) {
    cli::cli_abort(c(
      "Asset names in {.arg returns} and {.arg sample} are inconsistent.",
      "i" = "They must contain the same names in the same order."
    ))
  }

  invisible(sample)
}


compute_squared_mahalanobis <- function(
    returns,
    center,
    covariance
) {
  centered_returns <- sweep(
    returns,
    MARGIN = 2L,
    STATS = center,
    FUN = "-"
  )

  chol_covariance <- chol(
    covariance
  )

  whitened_returns <- forwardsolve(
    t(chol_covariance),
    t(centered_returns)
  )

  colSums(
    whitened_returns^2
  )
}


compute_chi_square_reference <- function(
    mahalanobis_sq,
    df
) {
  n_obs <- length(
    mahalanobis_sq
  )

  plotting_probabilities <- (
    seq_len(n_obs) - 0.5
  ) / n_obs

  reference_quantiles <- stats::qchisq(
    plotting_probabilities,
    df = df
  )

  ordering <- order(
    mahalanobis_sq
  )

  observation_quantiles <- numeric(
    n_obs
  )

  observation_quantiles[ordering] <-
    reference_quantiles

  observation_quantiles
}


compute_qq_correlation <- function(
    mahalanobis_sq,
    chi_square_quantile
) {
  if (length(mahalanobis_sq) < 2L) {
    return(
      NA_real_
    )
  }

  ordered_mahalanobis <- sort(
    mahalanobis_sq
  )

  ordered_reference <- sort(
    chi_square_quantile
  )

  if (
    stats::sd(ordered_mahalanobis) == 0 ||
    stats::sd(ordered_reference) == 0
  ) {
    return(
      NA_real_
    )
  }

  stats::cor(
    ordered_mahalanobis,
    ordered_reference
  )
}


new_unavailable_multivariate_distribution <- function(
    n_obs,
    n_assets,
    tail_cutoff,
    reason
) {
  observations <- tibble::tibble(
    observation = seq_len(n_obs),
    mahalanobis_sq = NA_real_,
    chi_square_quantile = NA_real_,
    tail_probability = NA_real_
  )

  summary <- tibble::tibble(
    n_obs = n_obs,
    n_assets = n_assets,
    reference_df = n_assets,
    mean_mahalanobis_sq = NA_real_,
    expected_mean = as.numeric(n_assets),
    max_mahalanobis_sq = NA_real_,
    qq_correlation = NA_real_,
    tail_cutoff = tail_cutoff,
    n_extreme = NA_integer_,
    extreme_share = NA_real_
  )

  list(
    available = FALSE,
    reason = reason,
    observations = observations,
    summary = summary
  )
}


compute_multivariate_distribution <- function(
    returns,
    sample,
    tail_cutoff = 0.01
) {
  returns <- as_returns_matrix(
    returns
  )

  tail_cutoff <- validate_multivariate_tail_cutoff(
    tail_cutoff
  )

  validate_multivariate_sample(
    returns = returns,
    sample = sample
  )

  n_obs <- sample$n_obs
  n_assets <- sample$n_assets

  conditioning <- compute_covariance_conditioning(
    covariance = sample$covariance,
    n_obs = n_obs
  )

  if (!isTRUE(conditioning$positive_definite[[1]])) {
    return(
      new_unavailable_multivariate_distribution(
        n_obs = n_obs,
        n_assets = n_assets,
        tail_cutoff = tail_cutoff,
        reason = "sample_covariance_not_positive_definite"
      )
    )
  }

  mahalanobis_sq <- compute_squared_mahalanobis(
    returns = returns,
    center = sample$mean,
    covariance = sample$covariance
  )

  chi_square_quantile <- compute_chi_square_reference(
    mahalanobis_sq = mahalanobis_sq,
    df = n_assets
  )

  tail_probability <- stats::pchisq(
    mahalanobis_sq,
    df = n_assets,
    lower.tail = FALSE
  )

  qq_correlation <- compute_qq_correlation(
    mahalanobis_sq = mahalanobis_sq,
    chi_square_quantile = chi_square_quantile
  )

  extreme <- tail_probability <
    tail_cutoff

  n_extreme <- sum(
    extreme
  )

  observations <- tibble::tibble(
    observation = seq_len(n_obs),
    mahalanobis_sq = mahalanobis_sq,
    chi_square_quantile = chi_square_quantile,
    tail_probability = tail_probability
  )

  summary <- tibble::tibble(
    n_obs = n_obs,
    n_assets = n_assets,
    reference_df = n_assets,
    mean_mahalanobis_sq = mean(
      mahalanobis_sq
    ),
    expected_mean = as.numeric(
      n_assets
    ),
    max_mahalanobis_sq = max(
      mahalanobis_sq
    ),
    qq_correlation = qq_correlation,
    tail_cutoff = tail_cutoff,
    n_extreme = as.integer(
      n_extreme
    ),
    extreme_share = n_extreme /
      n_obs
  )

  list(
    available = TRUE,
    reason = NA_character_,
    observations = observations,
    summary = summary
  )
}
