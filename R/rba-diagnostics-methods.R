summarize_marginal_diagnostics <- function(x) {
  valid_skewness <- x$skewness[
    is.finite(x$skewness)
  ]

  valid_kurtosis <- x$excess_kurtosis[
    is.finite(x$excess_kurtosis)
  ]

  valid_extremes <- x$n_extreme_3sd[
    !is.na(x$n_extreme_3sd)
  ]

  valid_extreme_shares <- x$extreme_share_3sd[
    !is.na(x$extreme_share_3sd)
  ]

  tibble::tibble(
    n_assets = nrow(x),
    n_undefined = sum(
      !is.finite(x$skewness) |
        !is.finite(x$excess_kurtosis)
    ),
    median_abs_skewness = safe_median(
      abs(valid_skewness)
    ),
    max_abs_skewness = safe_max(
      abs(valid_skewness)
    ),
    median_abs_excess_kurtosis = safe_median(
      abs(valid_kurtosis)
    ),
    max_abs_excess_kurtosis = safe_max(
      abs(valid_kurtosis)
    ),
    n_extreme_3sd = if (length(valid_extremes) == 0L) {
      NA_integer_
    } else {
      as.integer(sum(valid_extremes))
    },
    mean_extreme_share_3sd = safe_mean(
      valid_extreme_shares
    )
  )
}


summarize_temporal_diagnostics <- function(
    x,
    ljung_box_reference_level = 0.05
) {
  valid_returns_acf <- x$max_abs_autocorrelation[
    is.finite(x$max_abs_autocorrelation)
  ]

  valid_squared_acf <- x$squared_max_abs_autocorrelation[
    is.finite(x$squared_max_abs_autocorrelation)
  ]

  valid_returns_p <- x$ljung_box_p_value[
    is.finite(x$ljung_box_p_value)
  ]

  valid_squared_p <- x$squared_ljung_box_p_value[
    is.finite(x$squared_ljung_box_p_value)
  ]

  max_lag <- if (all(is.na(x$max_lag))) {
    NA_integer_
  } else {
    as.integer(
      max(
        x$max_lag,
        na.rm = TRUE
      )
    )
  }

  n_returns_ljung_box <- length(
    valid_returns_p
  )

  n_squared_ljung_box <- length(
    valid_squared_p
  )

  n_returns_below_reference <- if (n_returns_ljung_box == 0L) {
    NA_integer_
  } else {
    as.integer(
      sum(
        valid_returns_p <
          ljung_box_reference_level
      )
    )
  }

  n_squared_below_reference <- if (n_squared_ljung_box == 0L) {
    NA_integer_
  } else {
    as.integer(
      sum(
        valid_squared_p <
          ljung_box_reference_level
      )
    )
  }

  tibble::tibble(
    n_assets = nrow(x),
    max_lag = max_lag,
    n_returns_available = as.integer(
      sum(
        x$returns_available,
        na.rm = TRUE
      )
    ),
    returns_median_max_abs_autocorrelation = safe_median(
      valid_returns_acf
    ),
    returns_max_abs_autocorrelation = safe_max(
      valid_returns_acf
    ),
    n_returns_ljung_box = as.integer(
      n_returns_ljung_box
    ),
    n_returns_ljung_box_below_reference =
      n_returns_below_reference,
    returns_ljung_box_share_below_reference =
      if (n_returns_ljung_box == 0L) {
        NA_real_
      } else {
        n_returns_below_reference /
          n_returns_ljung_box
      },
    n_squared_available = as.integer(
      sum(
        x$squared_available,
        na.rm = TRUE
      )
    ),
    squared_median_max_abs_autocorrelation = safe_median(
      valid_squared_acf
    ),
    squared_max_abs_autocorrelation = safe_max(
      valid_squared_acf
    ),
    n_squared_ljung_box = as.integer(
      n_squared_ljung_box
    ),
    n_squared_ljung_box_below_reference =
      n_squared_below_reference,
    squared_ljung_box_share_below_reference =
      if (n_squared_ljung_box == 0L) {
        NA_real_
      } else {
        n_squared_below_reference /
          n_squared_ljung_box
      },
    ljung_box_reference_level =
      ljung_box_reference_level
  )
}


safe_mean <- function(x) {
  if (length(x) == 0L) {
    return(NA_real_)
  }

  mean(x)
}


safe_median <- function(x) {
  if (length(x) == 0L) {
    return(NA_real_)
  }

  stats::median(x)
}


safe_max <- function(x) {
  if (length(x) == 0L) {
    return(NA_real_)
  }

  max(x)
}


format_diagnostic_number <- function(
    x,
    digits = 4L
) {
  if (length(x) != 1L || is.na(x)) {
    return("NA")
  }

  if (is.infinite(x)) {
    return("Inf")
  }

  format(
    x,
    digits = digits,
    trim = TRUE,
    scientific = FALSE
  )
}


format_diagnostic_percentage <- function(
    x,
    digits = 3L
) {
  if (length(x) != 1L || is.na(x)) {
    return("NA")
  }

  paste0(
    format(
      100 * x,
      digits = digits,
      trim = TRUE,
      scientific = FALSE
    ),
    "%"
  )
}


format_diagnostic_fraction <- function(
    numerator,
    denominator
) {
  if (
    length(numerator) != 1L ||
    length(denominator) != 1L ||
    is.na(numerator) ||
    is.na(denominator) ||
    denominator == 0L
  ) {
    return("NA")
  }

  paste0(
    numerator,
    "/",
    denominator
  )
}


diagnostic_conditioning_row <- function(
    diagnostics,
    source
) {
  result <- diagnostics[
    diagnostics$source == source,
    ,
    drop = FALSE
  ]

  if (nrow(result) != 1L) {
    cli::cli_abort(
      "Expected exactly one {.val {source}} covariance diagnostic."
    )
  }

  result
}


#' @export
print.rba_diagnostics <- function(
    x,
    digits = 4L,
    ...
) {
  marginal <- summarize_marginal_diagnostics(
    x$marginal_distribution
  )

  multivariate <- x$multivariate_distribution

  temporal <- summarize_temporal_diagnostics(
    x$temporal_dependence
  )

  sample_conditioning <- diagnostic_conditioning_row(
    diagnostics = x$covariance_conditioning,
    source = "sample"
  )

  posterior_conditioning <- diagnostic_conditioning_row(
    diagnostics = x$covariance_conditioning,
    source = "posterior"
  )

  cat("<rba_diagnostics>\n\n")

  cat("Marginal distribution\n")

  cat(
    "  Median |skewness|:          ",
    format_diagnostic_number(
      marginal$median_abs_skewness,
      digits = digits
    ),
    "\n",
    sep = ""
  )

  cat(
    "  Max |skewness|:             ",
    format_diagnostic_number(
      marginal$max_abs_skewness,
      digits = digits
    ),
    "\n",
    sep = ""
  )

  cat(
    "  Median |excess kurtosis|:   ",
    format_diagnostic_number(
      marginal$median_abs_excess_kurtosis,
      digits = digits
    ),
    "\n",
    sep = ""
  )

  cat(
    "  Max |excess kurtosis|:      ",
    format_diagnostic_number(
      marginal$max_abs_excess_kurtosis,
      digits = digits
    ),
    "\n",
    sep = ""
  )

  cat(
    "  Observations beyond 3 sd:   ",
    if (is.na(marginal$n_extreme_3sd)) {
      "NA"
    } else {
      marginal$n_extreme_3sd
    },
    "\n",
    sep = ""
  )

  cat("\nMultivariate distribution\n")

  if (isTRUE(multivariate$available)) {
    multivariate_summary <- multivariate$summary

    cat("  Reference:                  chi-square\n")

    cat(
      "  Degrees of freedom:         ",
      multivariate_summary$reference_df,
      "\n",
      sep = ""
    )

    cat(
      "  QQ correlation:             ",
      format_diagnostic_number(
        multivariate_summary$qq_correlation,
        digits = digits
      ),
      "\n",
      sep = ""
    )

    cat(
      "  Extreme observations:       ",
      multivariate_summary$n_extreme,
      " (",
      format_diagnostic_percentage(
        multivariate_summary$extreme_share
      ),
      ")\n",
      sep = ""
    )

    cat(
      "  Reference tail cutoff:      ",
      format_diagnostic_percentage(
        multivariate_summary$tail_cutoff
      ),
      "\n",
      sep = ""
    )
  } else {
    cat("  Available:                  no\n")

    cat(
      "  Reason:                     ",
      multivariate$reason,
      "\n",
      sep = ""
    )
  }

  cat("\nTemporal dependence\n")

  cat(
    "  Maximum lag:                ",
    format_diagnostic_number(
      temporal$max_lag,
      digits = digits
    ),
    "\n",
    sep = ""
  )

  cat("  Returns\n")

  cat(
    "    Median max |ACF|:         ",
    format_diagnostic_number(
      temporal$returns_median_max_abs_autocorrelation,
      digits = digits
    ),
    "\n",
    sep = ""
  )

  cat(
    "    Max max |ACF|:            ",
    format_diagnostic_number(
      temporal$returns_max_abs_autocorrelation,
      digits = digits
    ),
    "\n",
    sep = ""
  )

  cat(
    "    Ljung-Box p < ",
    format_diagnostic_percentage(
      temporal$ljung_box_reference_level
    ),
    ":       ",
    format_diagnostic_fraction(
      temporal$n_returns_ljung_box_below_reference,
      temporal$n_returns_ljung_box
    ),
    "\n",
    sep = ""
  )

  cat("  Squared returns\n")

  cat(
    "    Median max |ACF|:         ",
    format_diagnostic_number(
      temporal$squared_median_max_abs_autocorrelation,
      digits = digits
    ),
    "\n",
    sep = ""
  )

  cat(
    "    Max max |ACF|:            ",
    format_diagnostic_number(
      temporal$squared_max_abs_autocorrelation,
      digits = digits
    ),
    "\n",
    sep = ""
  )

  cat(
    "    Ljung-Box p < ",
    format_diagnostic_percentage(
      temporal$ljung_box_reference_level
    ),
    ":       ",
    format_diagnostic_fraction(
      temporal$n_squared_ljung_box_below_reference,
      temporal$n_squared_ljung_box
    ),
    "\n",
    sep = ""
  )

  cat("\nCovariance conditioning\n")

  cat(
    "  Sample rank:                ",
    sample_conditioning$rank,
    "/",
    sample_conditioning$n_assets,
    "\n",
    sep = ""
  )

  cat(
    "  Sample condition number:    ",
    format_diagnostic_number(
      sample_conditioning$condition_number,
      digits = digits
    ),
    "\n",
    sep = ""
  )

  cat(
    "  Posterior rank:             ",
    posterior_conditioning$rank,
    "/",
    posterior_conditioning$n_assets,
    "\n",
    sep = ""
  )

  cat(
    "  Posterior condition number: ",
    format_diagnostic_number(
      posterior_conditioning$condition_number,
      digits = digits
    ),
    "\n",
    sep = ""
  )

  invisible(x)
}


#' Summarize RBA model diagnostics
#'
#' @param object An object of class `rba_diagnostics`.
#' @param ... Additional arguments, currently unused.
#'
#' @return An object of class `summary_rba_diagnostics`.
#'
#' @export
summary.rba_diagnostics <- function(
    object,
    ...
) {
  structure(
    list(
      marginal = summarize_marginal_diagnostics(
        object$marginal_distribution
      ),
      multivariate = object$multivariate_distribution$summary,
      multivariate_available =
        object$multivariate_distribution$available,
      multivariate_reason =
        object$multivariate_distribution$reason,
      temporal = summarize_temporal_diagnostics(
        object$temporal_dependence
      ),
      covariance_conditioning =
        object$covariance_conditioning
    ),
    class = c(
      "summary_rba_diagnostics",
      "list"
    )
  )
}


#' @export
print.summary_rba_diagnostics <- function(
    x,
    digits = 4L,
    ...
) {
  cat("<summary_rba_diagnostics>\n\n")

  cat("Marginal distribution\n")

  print(
    format_marginal_diagnostic_summary(
      x$marginal,
      digits = digits
    ),
    row.names = FALSE
  )

  cat("\nMultivariate distribution\n")

  if (isTRUE(x$multivariate_available)) {
    print(
      format_multivariate_diagnostic_summary(
        x$multivariate,
        digits = digits
      ),
      row.names = FALSE
    )
  } else {
    cat("  Available: no\n")

    cat(
      "  Reason:    ",
      x$multivariate_reason,
      "\n",
      sep = ""
    )
  }

  cat("\nTemporal dependence\n")

  print(
    format_temporal_diagnostic_summary(
      x$temporal,
      digits = digits
    ),
    row.names = FALSE
  )

  cat("\nCovariance conditioning\n")

  print(
    format_covariance_diagnostic_summary(
      x$covariance_conditioning,
      digits = digits
    ),
    row.names = FALSE
  )

  invisible(x)
}


format_marginal_diagnostic_summary <- function(
    x,
    digits = 4L
) {
  output <- x

  numeric_columns <- c(
    "median_abs_skewness",
    "max_abs_skewness",
    "median_abs_excess_kurtosis",
    "max_abs_excess_kurtosis",
    "mean_extreme_share_3sd"
  )

  output[numeric_columns] <- lapply(
    output[numeric_columns],
    format_diagnostic_number,
    digits = digits
  )

  output
}


format_multivariate_diagnostic_summary <- function(
    x,
    digits = 4L
) {
  output <- x

  numeric_columns <- c(
    "mean_mahalanobis_sq",
    "expected_mean",
    "max_mahalanobis_sq",
    "qq_correlation"
  )

  output[numeric_columns] <- lapply(
    output[numeric_columns],
    format_diagnostic_number,
    digits = digits
  )

  output$tail_cutoff <- format_diagnostic_percentage(
    output$tail_cutoff
  )

  output$extreme_share <- format_diagnostic_percentage(
    output$extreme_share
  )

  output
}


format_temporal_diagnostic_summary <- function(
    x,
    digits = 4L
) {
  output <- x

  numeric_columns <- c(
    "returns_median_max_abs_autocorrelation",
    "returns_max_abs_autocorrelation",
    "squared_median_max_abs_autocorrelation",
    "squared_max_abs_autocorrelation"
  )

  output[numeric_columns] <- lapply(
    output[numeric_columns],
    format_diagnostic_number,
    digits = digits
  )

  output$returns_ljung_box_share_below_reference <-
    format_diagnostic_percentage(
      output$returns_ljung_box_share_below_reference
    )

  output$squared_ljung_box_share_below_reference <-
    format_diagnostic_percentage(
      output$squared_ljung_box_share_below_reference
    )

  output$ljung_box_reference_level <-
    format_diagnostic_percentage(
      output$ljung_box_reference_level
    )

  output
}


format_covariance_diagnostic_summary <- function(
    x,
    digits = 4L
) {
  output <- x

  numeric_columns <- c(
    "observations_per_asset",
    "min_eigenvalue",
    "max_eigenvalue",
    "condition_number"
  )

  output[numeric_columns] <- lapply(
    output[numeric_columns],
    format_diagnostic_number,
    digits = digits
  )

  output
}
