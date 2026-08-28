resolve_temporal_max_lag <- function(
    max_lag,
    n_obs
) {
  n_obs <- validate_n_obs(
    n_obs
  )

  if (is.null(max_lag)) {
    if (n_obs < 2L) {
      return(
        NA_integer_
      )
    }

    return(
      min(
        10L,
        n_obs - 1L
      )
    )
  }

  is_valid <- is.numeric(max_lag) &&
    length(max_lag) == 1L &&
    !is.na(max_lag) &&
    is.finite(max_lag) &&
    max_lag >= 1 &&
    max_lag == floor(max_lag)

  if (!is_valid) {
    cli::cli_abort(
      "{.arg max_lag} must be a positive integer."
    )
  }

  max_lag <- as.integer(
    max_lag
  )

  if (max_lag >= n_obs) {
    cli::cli_abort(c(
      "{.arg max_lag} must be smaller than the number of observations.",
      "i" = "Observations: {n_obs}.",
      "x" = "Requested maximum lag: {max_lag}."
    ))
  }

  max_lag
}


has_positive_empirical_variance <- function(x) {
  centered <- x - mean(x)

  mean(centered^2) > 0
}


compute_autocorrelations <- function(
    x,
    max_lag
) {
  autocorrelation <- stats::acf(
    x,
    lag.max = max_lag,
    plot = FALSE,
    demean = TRUE
  )$acf

  as.numeric(
    autocorrelation[-1]
  )
}


compute_serial_dependence_statistics <- function(
    x,
    max_lag
) {
  if (is.na(max_lag)) {
    return(
      list(
        available = FALSE,
        reason = "insufficient_observations",
        lag1_autocorrelation = NA_real_,
        max_abs_autocorrelation = NA_real_,
        max_abs_autocorrelation_lag = NA_integer_,
        ljung_box_statistic = NA_real_,
        ljung_box_p_value = NA_real_
      )
    )
  }

  if (!has_positive_empirical_variance(x)) {
    return(
      list(
        available = FALSE,
        reason = "zero_variance",
        lag1_autocorrelation = NA_real_,
        max_abs_autocorrelation = NA_real_,
        max_abs_autocorrelation_lag = NA_integer_,
        ljung_box_statistic = NA_real_,
        ljung_box_p_value = NA_real_
      )
    )
  }

  autocorrelations <- compute_autocorrelations(
    x = x,
    max_lag = max_lag
  )

  max_index <- which.max(
    abs(autocorrelations)
  )

  ljung_box <- stats::Box.test(
    x,
    lag = max_lag,
    type = "Ljung-Box",
    fitdf = 0
  )

  list(
    available = TRUE,
    reason = NA_character_,
    lag1_autocorrelation = autocorrelations[[1]],
    max_abs_autocorrelation = abs(
      autocorrelations[[max_index]]
    ),
    max_abs_autocorrelation_lag = as.integer(
      max_index
    ),
    ljung_box_statistic = unname(
      ljung_box$statistic
    ),
    ljung_box_p_value = ljung_box$p.value
  )
}


compute_asset_temporal_dependence <- function(
    x,
    asset,
    max_lag
) {
  n_obs <- length(
    x
  )

  returns_dependence <- compute_serial_dependence_statistics(
    x = x,
    max_lag = max_lag
  )

  centered_returns <- x - mean(x)

  squared_returns <- centered_returns^2

  squared_dependence <- compute_serial_dependence_statistics(
    x = squared_returns,
    max_lag = max_lag
  )

  tibble::tibble(
    asset = asset,
    n_obs = n_obs,
    max_lag = max_lag,
    returns_available = returns_dependence$available,
    returns_reason = returns_dependence$reason,
    lag1_autocorrelation =
      returns_dependence$lag1_autocorrelation,
    max_abs_autocorrelation =
      returns_dependence$max_abs_autocorrelation,
    max_abs_autocorrelation_lag =
      returns_dependence$max_abs_autocorrelation_lag,
    ljung_box_statistic =
      returns_dependence$ljung_box_statistic,
    ljung_box_p_value =
      returns_dependence$ljung_box_p_value,
    squared_available = squared_dependence$available,
    squared_reason = squared_dependence$reason,
    squared_lag1_autocorrelation =
      squared_dependence$lag1_autocorrelation,
    squared_max_abs_autocorrelation =
      squared_dependence$max_abs_autocorrelation,
    squared_max_abs_autocorrelation_lag =
      squared_dependence$max_abs_autocorrelation_lag,
    squared_ljung_box_statistic =
      squared_dependence$ljung_box_statistic,
    squared_ljung_box_p_value =
      squared_dependence$ljung_box_p_value
  )
}


compute_temporal_dependence <- function(
    returns,
    max_lag = NULL
) {
  returns <- as_returns_matrix(
    returns
  )

  n_obs <- nrow(
    returns
  )

  n_assets <- ncol(
    returns
  )

  max_lag <- resolve_temporal_max_lag(
    max_lag = max_lag,
    n_obs = n_obs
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
      compute_asset_temporal_dependence(
        x = returns[, asset_index],
        asset = asset_names[[asset_index]],
        max_lag = max_lag
      )
    }
  )

  dplyr::bind_rows(
    diagnostics
  )
}
