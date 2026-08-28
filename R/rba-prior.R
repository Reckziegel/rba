#' Create a Normal-Inverse-Wishart prior specification
#'
#' Creates a prior specification for the mean vector and covariance matrix
#' under the Normal-Inverse-Wishart parameterization used by Meucci.
#'
#' @param mean Numeric vector containing the prior mean of each asset.
#' @param covariance Numeric, symmetric, positive-definite covariance matrix.
#' @param mean_weight Numeric scalar strictly between 0 and 1. Represents the
#'   desired prior weight in the posterior mean update.
#' @param covariance_weight Numeric scalar strictly between 0 and 1. Represents
#'   the desired relative weight of the prior covariance component against the
#'   sample covariance component.
#'
#' @details
#' The prior weights provide an intuitive representation of the confidence
#' assigned to the prior relative to the observed data.
#'
#' For a sample containing \eqn{T} observations, `mean_weight` is converted
#' into the Normal-Inverse-Wishart mean strength according to
#'
#' \deqn{
#' T_0 = T \frac{w_\mu}{1 - w_\mu}.
#' }
#'
#' Therefore, a `mean_weight` of `0.8` means that the posterior mean combines
#' 80% prior information with 20% sample information.
#'
#' Similarly, `covariance_weight` determines
#'
#' \deqn{
#' \nu_0 = T \frac{w_\Sigma}{1 - w_\Sigma}.
#' }
#'
#' This weight describes the relative contribution of the prior covariance and
#' sample covariance components. The full NIW covariance update also contains
#' an adjustment for disagreement between the prior and sample means, so this
#' is not an exact decomposition of the final posterior covariance.
#'
#' The corresponding strengths are resolved only when the prior is combined
#' with data in `rba_fit()`.
#'
#' Asset names are preserved when supplied. If names are available only in
#' `mean` or only in `covariance`, they are propagated to the other object.
#'
#' @return An object of class `rba_prior`.
#'
#' @examples
#' covariance <- matrix(
#'   c(
#'     0.04, 0.01,
#'     0.01, 0.09
#'   ),
#'   nrow = 2,
#'   dimnames = list(
#'     c("asset_a", "asset_b"),
#'     c("asset_a", "asset_b")
#'   )
#' )
#'
#' prior <- rba_prior(
#'   mean = c(asset_a = 0.01, asset_b = 0.015),
#'   covariance = covariance,
#'   mean_weight = 0.8,
#'   covariance_weight = 0.5
#' )
#'
#' prior
#'
#' @export
rba_prior <- function(
    mean,
    covariance,
    mean_weight,
    covariance_weight
) {
  mean <- validate_prior_mean(mean)

  covariance <- validate_prior_covariance(
    covariance = covariance,
    n_assets = length(mean)
  )

  named_inputs <- reconcile_prior_names(
    mean = mean,
    covariance = covariance
  )

  mean_weight <- validate_prior_weight(
    mean_weight,
    arg = "mean_weight"
  )

  covariance_weight <- validate_prior_weight(
    covariance_weight,
    arg = "covariance_weight"
  )

  new_rba_prior(
    mean = named_inputs$mean,
    covariance = named_inputs$covariance,
    mean_weight = mean_weight,
    covariance_weight = covariance_weight
  )
}


new_rba_prior <- function(
    mean,
    covariance,
    mean_weight,
    covariance_weight
) {
  structure(
    list(
      mean = mean,
      covariance = covariance,
      mean_weight = mean_weight,
      covariance_weight = covariance_weight
    ),
    class = "rba_prior"
  )
}


validate_prior_mean <- function(mean) {
  is_numeric_vector <- is.numeric(mean) &&
    is.null(dim(mean)) &&
    length(mean) > 0L

  if (!is_numeric_vector) {
    cli::cli_abort(
      "{.arg mean} must be a non-empty numeric vector."
    )
  }

  if (!all(is.finite(mean))) {
    cli::cli_abort(
      "{.arg mean} must contain only finite values."
    )
  }

  mean
}


validate_prior_covariance <- function(covariance, n_assets) {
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

  if (nrow(covariance) != n_assets) {
    cli::cli_abort(c(
      "{.arg covariance} has incompatible dimensions.",
      "i" = "Expected a {n_assets} x {n_assets} matrix.",
      "x" = paste0(
        "Received a ",
        nrow(covariance),
        " x ",
        ncol(covariance),
        " matrix."
      )
    ))
  }

  if (!all(is.finite(covariance))) {
    cli::cli_abort(
      "{.arg covariance} must contain only finite values."
    )
  }

  scale <- max(1, max(abs(covariance)))
  tolerance <- sqrt(.Machine$double.eps) * scale

  symmetry_error <- max(abs(covariance - t(covariance)))

  if (symmetry_error > tolerance) {
    cli::cli_abort(
      "{.arg covariance} must be symmetric."
    )
  }

  is_positive_definite <- tryCatch(
    {
      chol(covariance)
      TRUE
    },
    error = function(cnd) {
      FALSE
    }
  )

  if (!is_positive_definite) {
    cli::cli_abort(
      "{.arg covariance} must be positive definite."
    )
  }

  covariance
}


reconcile_prior_names <- function(mean, covariance) {
  mean_names <- names(mean)
  covariance_dimnames <- dimnames(covariance)

  covariance_row_names <- if (is.null(covariance_dimnames)) {
    NULL
  } else {
    covariance_dimnames[[1]]
  }

  covariance_col_names <- if (is.null(covariance_dimnames)) {
    NULL
  } else {
    covariance_dimnames[[2]]
  }

  validate_prior_asset_names(
    mean_names,
    source = "Asset names in `mean`"
  )

  has_row_names <- !is.null(covariance_row_names)
  has_col_names <- !is.null(covariance_col_names)

  if (xor(has_row_names, has_col_names)) {
    cli::cli_abort(
      paste(
        "{.arg covariance} must have both row and column names",
        "when either is supplied."
      )
    )
  }

  if (has_row_names) {
    validate_prior_asset_names(
      covariance_row_names,
      source = "Row names of `covariance`"
    )

    validate_prior_asset_names(
      covariance_col_names,
      source = "Column names of `covariance`"
    )

    if (!identical(covariance_row_names, covariance_col_names)) {
      cli::cli_abort(
        "Row and column names of {.arg covariance} must be identical."
      )
    }
  }

  covariance_names <- covariance_row_names

  if (!is.null(mean_names) && !is.null(covariance_names)) {
    if (!identical(mean_names, covariance_names)) {
      cli::cli_abort(c(
        "Asset names in {.arg mean} and {.arg covariance} are inconsistent.",
        "i" = "They must contain the same names in the same order."
      ))
    }
  }

  if (!is.null(mean_names) && is.null(covariance_names)) {
    dimnames(covariance) <- list(mean_names, mean_names)
  }

  if (is.null(mean_names) && !is.null(covariance_names)) {
    names(mean) <- covariance_names
  }

  list(
    mean = mean,
    covariance = covariance
  )
}


validate_prior_asset_names <- function(asset_names, source) {
  if (is.null(asset_names)) {
    return(invisible(NULL))
  }

  has_invalid_names <- anyNA(asset_names) ||
    any(asset_names == "") ||
    anyDuplicated(asset_names) > 0L

  if (has_invalid_names) {
    cli::cli_abort(
      "{source} must be non-missing, non-empty, and unique."
    )
  }

  invisible(asset_names)
}


validate_prior_weight <- function(weight, arg) {
  is_scalar_numeric <- is.numeric(weight) &&
    length(weight) == 1L &&
    !is.na(weight) &&
    is.finite(weight)

  if (!is_scalar_numeric) {
    cli::cli_abort(
      "{.arg {arg}} must be a finite numeric scalar."
    )
  }

  if (weight <= 0 || weight >= 1) {
    cli::cli_abort(
      "{.arg {arg}} must be strictly between 0 and 1."
    )
  }

  as.numeric(weight)
}


prior_weight_to_strength <- function(weight, n_obs) {
  n_obs * weight / (1 - weight)
}


format_prior_weight <- function(weight) {
  percentage <- 100 * weight

  paste0(
    format(
      percentage,
      digits = 4,
      trim = TRUE,
      scientific = FALSE
    ),
    "%"
  )
}


#' @export
print.rba_prior <- function(x, ...) {
  n_assets <- length(x$mean)
  asset_names <- names(x$mean)

  cat("<rba_prior>\n\n")

  if (is.null(asset_names)) {
    cat("Assets:", n_assets, "\n")
  } else {
    n_show <- min(n_assets, 5L)

    asset_label <- paste(
      asset_names[seq_len(n_show)],
      collapse = ", "
    )

    if (n_assets > n_show) {
      asset_label <- paste0(asset_label, ", ...")
    }

    cat(
      "Assets:",
      n_assets,
      paste0("(", asset_label, ")"),
      "\n"
    )
  }

  cat(
    "Mean prior weight:",
    format_prior_weight(x$mean_weight),
    "\n"
  )

  cat(
    "Covariance prior weight:",
    format_prior_weight(x$covariance_weight),
    "(relative)\n"
  )

  invisible(x)
}
