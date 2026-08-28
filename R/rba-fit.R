#' Fit a Robust Bayesian Allocation model
#'
#' Combines historical returns with a Normal-Inverse-Wishart prior to obtain
#' the posterior distribution of the mean vector and covariance matrix.
#'
#' @param returns Numeric matrix or data frame. Rows represent observations
#'   and columns represent assets.
#' @param prior An object created by [rba_prior()].
#'
#' @return An object of class `rba_fit`.
#'
#' @details
#' `rba_fit()` implements the conjugate Normal-Inverse-Wishart update used by
#' Meucci. The function performs statistical estimation only. It does not
#' optimize portfolio weights or select an allocation.
#'
#' The prior weights stored in `prior` are converted internally into
#' equivalent pseudo-observation strengths using the number of observations
#' available in `returns`.
#'
#' The fitted object stores normalized return data, sample statistics, prior
#' information, posterior parameters, model diagnostics, and metadata
#' separately.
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
#' fit
#'
#' @export
rba_fit <- function(returns, prior) {
  if (!inherits(prior, "rba_prior")) {
    cli::cli_abort(
      "{.arg prior} must be an {.cls rba_prior} object."
    )
  }

  returns_matrix <- as_returns_matrix(
    returns
  )

  inputs <- reconcile_fit_assets(
    returns = returns_matrix,
    prior = prior
  )

  sample <- compute_sample_statistics(
    inputs$returns
  )

  posterior <- compute_niw_posterior(
    sample_mean = sample$mean,
    sample_covariance = sample$covariance,
    n_obs = sample$n_obs,
    prior = inputs$prior
  )

  diagnostics <- compute_rba_diagnostics(
    data = inputs$returns,
    sample = sample,
    posterior = posterior
  )

  new_rba_fit(
    data = inputs$returns,
    sample = sample,
    prior = inputs$prior,
    posterior = posterior,
    diagnostics = diagnostics
  )
}


new_rba_fit <- function(
    data,
    sample,
    prior,
    posterior,
    diagnostics
) {
  structure(
    list(
      data = data,
      sample = sample,
      prior = prior,
      posterior = posterior,
      diagnostics = diagnostics,
      metadata = list(
        distribution = "multivariate_normal",
        dynamics = "iid"
      )
    ),
    class = "rba_fit"
  )
}


reconcile_fit_assets <- function(
    returns,
    prior
) {
  n_assets_data <- ncol(
    returns
  )

  n_assets_prior <- length(
    prior$mean
  )

  if (n_assets_data != n_assets_prior) {
    cli::cli_abort(c(
      "The data and prior contain different numbers of assets.",
      "i" = "Data: {n_assets_data} assets.",
      "x" = "Prior: {n_assets_prior} assets."
    ))
  }

  data_names <- colnames(
    returns
  )

  prior_names <- names(
    prior$mean
  )

  if (!is.null(data_names) && !is.null(prior_names)) {
    if (!identical(data_names, prior_names)) {
      cli::cli_abort(c(
        "Asset names in {.arg returns} and {.arg prior} are inconsistent.",
        "i" = "They must contain the same names in the same order."
      ))
    }

    return(
      list(
        returns = returns,
        prior = prior
      )
    )
  }

  if (is.null(data_names) && !is.null(prior_names)) {
    colnames(returns) <- prior_names

    return(
      list(
        returns = returns,
        prior = prior
      )
    )
  }

  if (!is.null(data_names) && is.null(prior_names)) {
    resolved_prior <- prior

    names(resolved_prior$mean) <- data_names

    dimnames(resolved_prior$covariance) <- list(
      data_names,
      data_names
    )

    return(
      list(
        returns = returns,
        prior = resolved_prior
      )
    )
  }

  list(
    returns = returns,
    prior = prior
  )
}


fit_prior_information <- function(x) {
  n_obs <- x$sample$n_obs

  mean_strength <- prior_weight_to_strength(
    weight = x$prior$mean_weight,
    n_obs = n_obs
  )

  covariance_strength <- prior_weight_to_strength(
    weight = x$prior$covariance_weight,
    n_obs = n_obs
  )

  list(
    mean = list(
      prior_weight = x$prior$mean_weight,
      sample_weight = 1 - x$prior$mean_weight,
      prior_strength = mean_strength,
      posterior_strength = mean_strength + n_obs
    ),
    covariance = list(
      prior_weight = x$prior$covariance_weight,
      sample_weight = 1 - x$prior$covariance_weight,
      prior_strength = covariance_strength,
      posterior_strength = covariance_strength + n_obs
    )
  )
}


fit_diagnostics_information <- function(x) {
  multivariate_available <- isTRUE(
    x$diagnostics$multivariate_distribution$available
  )

  temporal_available <- any(
    x$diagnostics$temporal_dependence$returns_available |
      x$diagnostics$temporal_dependence$squared_available,
    na.rm = TRUE
  )

  list(
    marginal_distribution = "available",
    multivariate_distribution = if (multivariate_available) {
      "available"
    } else {
      "unavailable"
    },
    temporal_dependence = if (temporal_available) {
      "available"
    } else {
      "unavailable"
    },
    covariance_conditioning = "available"
  )
}


fit_mean_summary <- function(x) {
  n_assets <- x$sample$n_assets
  asset_names <- x$sample$asset_names

  if (is.null(asset_names)) {
    asset_names <- paste0(
      "asset_",
      seq_len(n_assets)
    )
  }

  data.frame(
    asset = asset_names,
    prior = unname(x$prior$mean),
    sample = unname(x$sample$mean),
    posterior = unname(x$posterior$mean),
    stringsAsFactors = FALSE
  )
}


format_fit_number <- function(
    x,
    digits = 4L
) {
  format(
    x,
    digits = digits,
    trim = TRUE,
    scientific = FALSE
  )
}


#' @export
print.rba_fit <- function(x, ...) {
  n_assets <- x$sample$n_assets
  n_obs <- x$sample$n_obs
  observations_per_asset <- n_obs /
    n_assets

  prior_info <- fit_prior_information(
    x
  )

  cat("<rba_fit>\n\n")

  cat("Data\n")

  cat(
    "  Assets:             ",
    n_assets,
    "\n",
    sep = ""
  )

  cat(
    "  Observations:       ",
    n_obs,
    "\n",
    sep = ""
  )

  cat(
    "  Observations/asset: ",
    format_fit_number(
      observations_per_asset
    ),
    "\n",
    sep = ""
  )

  cat("\nModel\n")
  cat("  Distribution: multivariate normal\n")
  cat("  Dynamics:     iid\n")

  cat("\nPrior information\n")

  cat(
    "  Mean:       ",
    format_prior_weight(
      prior_info$mean$prior_weight
    ),
    " prior / ",
    format_prior_weight(
      prior_info$mean$sample_weight
    ),
    " data\n",
    sep = ""
  )

  cat(
    "  Covariance: ",
    format_prior_weight(
      prior_info$covariance$prior_weight
    ),
    " prior / ",
    format_prior_weight(
      prior_info$covariance$sample_weight
    ),
    " data (relative)\n",
    sep = ""
  )

  invisible(x)
}


#' Summarize a Robust Bayesian Allocation fit
#'
#' @param object An object of class `rba_fit`.
#' @param ... Additional arguments, currently unused.
#'
#' @return An object of class `summary_rba_fit`.
#'
#' @export
summary.rba_fit <- function(
    object,
    ...
) {
  prior_info <- fit_prior_information(
    object
  )

  diagnostics_info <- fit_diagnostics_information(
    object
  )

  structure(
    list(
      n_assets = object$sample$n_assets,
      n_obs = object$sample$n_obs,
      observations_per_asset = (
        object$sample$n_obs /
          object$sample$n_assets
      ),
      distribution = object$metadata$distribution,
      dynamics = object$metadata$dynamics,
      prior_information = prior_info,
      means = fit_mean_summary(object),
      diagnostics = diagnostics_info
    ),
    class = "summary_rba_fit"
  )
}


#' @export
print.summary_rba_fit <- function(
    x,
    digits = 4L,
    ...
) {
  cat("<summary_rba_fit>\n\n")

  cat("Data\n")

  cat(
    "  Assets:             ",
    x$n_assets,
    "\n",
    sep = ""
  )

  cat(
    "  Observations:       ",
    x$n_obs,
    "\n",
    sep = ""
  )

  cat(
    "  Observations/asset: ",
    format_fit_number(
      x$observations_per_asset,
      digits = digits
    ),
    "\n",
    sep = ""
  )

  cat("\nModel\n")
  cat("  Distribution: multivariate normal\n")
  cat("  Dynamics:     iid\n")

  cat("\nPrior information\n")

  cat("  Mean\n")

  cat(
    "    Prior weight:       ",
    format_prior_weight(
      x$prior_information$mean$prior_weight
    ),
    "\n",
    sep = ""
  )

  cat(
    "    Sample weight:      ",
    format_prior_weight(
      x$prior_information$mean$sample_weight
    ),
    "\n",
    sep = ""
  )

  cat(
    "    Prior strength:     ",
    format_fit_number(
      x$prior_information$mean$prior_strength,
      digits = digits
    ),
    " pseudo-observations\n",
    sep = ""
  )

  cat(
    "    Posterior strength: ",
    format_fit_number(
      x$prior_information$mean$posterior_strength,
      digits = digits
    ),
    "\n",
    sep = ""
  )

  cat("\n  Covariance\n")

  cat(
    "    Prior weight:       ",
    format_prior_weight(
      x$prior_information$covariance$prior_weight
    ),
    " (relative)\n",
    sep = ""
  )

  cat(
    "    Sample weight:      ",
    format_prior_weight(
      x$prior_information$covariance$sample_weight
    ),
    " (relative)\n",
    sep = ""
  )

  cat(
    "    Prior strength:     ",
    format_fit_number(
      x$prior_information$covariance$prior_strength,
      digits = digits
    ),
    " pseudo-observations\n",
    sep = ""
  )

  cat(
    "    Posterior strength: ",
    format_fit_number(
      x$prior_information$covariance$posterior_strength,
      digits = digits
    ),
    "\n",
    sep = ""
  )

  cat("\nExpected returns\n")

  print(
    format_mean_summary(
      x$means,
      digits = digits
    ),
    row.names = FALSE
  )

  cat("\nDiagnostics\n")

  cat(
    "  Marginal distribution:     ",
    x$diagnostics$marginal_distribution,
    "\n",
    sep = ""
  )

  cat(
    "  Multivariate distribution: ",
    x$diagnostics$multivariate_distribution,
    "\n",
    sep = ""
  )

  cat(
    "  Temporal dependence:       ",
    x$diagnostics$temporal_dependence,
    "\n",
    sep = ""
  )

  cat(
    "  Covariance conditioning:   ",
    x$diagnostics$covariance_conditioning,
    "\n",
    sep = ""
  )

  cat("\nUse rba_diagnostics() for details.\n")

  invisible(x)
}


format_mean_summary <- function(
    x,
    digits = 4L
) {
  output <- x

  numeric_columns <- c(
    "prior",
    "sample",
    "posterior"
  )

  output[numeric_columns] <- lapply(
    output[numeric_columns],
    format_fit_number,
    digits = digits
  )

  names(output) <- c(
    "Asset",
    "Prior",
    "Sample",
    "Posterior"
  )

  output
}
