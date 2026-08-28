as_returns_matrix <- function(
    returns,
    arg = "returns"
) {
  if (is.matrix(returns)) {
    if (!is.numeric(returns)) {
      cli::cli_abort(
        "{.arg {arg}} must be numeric."
      )
    }

    returns_matrix <- returns
  } else if (is.data.frame(returns)) {
    numeric_columns <- vapply(
      returns,
      is.numeric,
      logical(1)
    )

    if (!all(numeric_columns)) {
      invalid_columns <- names(returns)[!numeric_columns]

      cli::cli_abort(c(
        "All columns of {.arg {arg}} must be numeric.",
        "x" = paste0(
          "Non-numeric columns: ",
          paste(invalid_columns, collapse = ", "),
          "."
        )
      ))
    }

    returns_matrix <- as.matrix(
      returns
    )
  } else {
    cli::cli_abort(
      "{.arg {arg}} must be a numeric matrix or data frame."
    )
  }

  if (nrow(returns_matrix) == 0L) {
    cli::cli_abort(
      "{.arg {arg}} must contain at least one observation."
    )
  }

  if (ncol(returns_matrix) == 0L) {
    cli::cli_abort(
      "{.arg {arg}} must contain at least one asset."
    )
  }

  if (!all(is.finite(returns_matrix))) {
    cli::cli_abort(
      "{.arg {arg}} must contain only finite values."
    )
  }

  validate_returns_asset_names(
    asset_names = colnames(returns_matrix),
    arg = arg
  )

  returns_matrix
}


validate_returns_asset_names <- function(
    asset_names,
    arg = "returns"
) {
  if (is.null(asset_names)) {
    return(
      invisible(NULL)
    )
  }

  has_invalid_names <- anyNA(asset_names) ||
    any(asset_names == "") ||
    anyDuplicated(asset_names) > 0L

  if (has_invalid_names) {
    cli::cli_abort(
      paste(
        "Asset names in {.arg {arg}} must be non-missing,",
        "non-empty, and unique."
      )
    )
  }

  invisible(asset_names)
}


compute_sample_statistics <- function(returns) {
  returns_matrix <- as_returns_matrix(returns)

  n_obs <- nrow(returns_matrix)
  n_assets <- ncol(returns_matrix)
  asset_names <- colnames(returns_matrix)

  sample_mean <- colMeans(returns_matrix)

  centered_returns <- sweep(
    returns_matrix,
    MARGIN = 2L,
    STATS = sample_mean,
    FUN = "-"
  )

  sample_covariance <- crossprod(centered_returns) / n_obs

  if (!is.null(asset_names)) {
    names(sample_mean) <- asset_names

    dimnames(sample_covariance) <- list(
      asset_names,
      asset_names
    )
  }

  list(
    n_obs = n_obs,
    n_assets = n_assets,
    mean = sample_mean,
    covariance = sample_covariance,
    asset_names = asset_names
  )
}
