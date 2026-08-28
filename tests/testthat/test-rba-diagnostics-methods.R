make_diagnostics_method_fit <- function() {
  asset_names <- c(
    "asset_a",
    "asset_b"
  )

  returns <- matrix(
    c(
      -2, -1,
      -1,  1,
      0, -2,
      1,  2,
      2,  0,
      3,  1
    ),
    nrow = 6,
    byrow = TRUE,
    dimnames = list(
      NULL,
      asset_names
    )
  )

  prior_covariance <- diag(
    2
  )

  dimnames(prior_covariance) <- list(
    asset_names,
    asset_names
  )

  prior <- rba_prior(
    mean = stats::setNames(
      rep(0, 2),
      asset_names
    ),
    covariance = prior_covariance,
    mean_weight = 0.5,
    covariance_weight = 0.5
  )

  rba_fit(
    returns = returns,
    prior = prior
  )
}


make_unavailable_diagnostics_method_fit <- function() {
  asset_names <- c(
    "asset_a",
    "asset_b",
    "asset_c"
  )

  returns <- matrix(
    c(
      0.01, 0.02, 0.03,
      0.03, 0.01, 0.04
    ),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(
      NULL,
      asset_names
    )
  )

  covariance <- diag(
    3
  )

  dimnames(covariance) <- list(
    asset_names,
    asset_names
  )

  prior <- rba_prior(
    mean = stats::setNames(
      rep(0, 3),
      asset_names
    ),
    covariance = covariance,
    mean_weight = 0.5,
    covariance_weight = 0.8
  )

  rba_fit(
    returns = returns,
    prior = prior
  )
}


test_that("fit diagnostics have the rba_diagnostics class", {
  fit <- make_diagnostics_method_fit()

  expect_s3_class(
    fit$diagnostics,
    "rba_diagnostics"
  )

  expect_type(
    fit$diagnostics,
    "list"
  )
})


test_that("rba_diagnostics preserves diagnostic components", {
  fit <- make_diagnostics_method_fit()

  expect_named(
    fit$diagnostics,
    c(
      "marginal_distribution",
      "multivariate_distribution",
      "temporal_dependence",
      "covariance_conditioning"
    )
  )
})


test_that("marginal summary aggregates asset diagnostics", {
  fit <- make_diagnostics_method_fit()

  marginal <- summarize_marginal_diagnostics(
    fit$diagnostics$marginal_distribution
  )

  expect_s3_class(
    marginal,
    "tbl_df"
  )

  expect_identical(
    marginal$n_assets,
    2L
  )

  expect_true(
    marginal$median_abs_skewness >= 0
  )

  expect_true(
    marginal$max_abs_skewness >=
      marginal$median_abs_skewness
  )

  expect_true(
    marginal$median_abs_excess_kurtosis >= 0
  )

  expect_true(
    marginal$max_abs_excess_kurtosis >=
      marginal$median_abs_excess_kurtosis
  )
})


test_that("marginal summary handles undefined asset moments", {
  diagnostics <- tibble::tibble(
    asset = c(
      "asset_a",
      "asset_b"
    ),
    n_obs = c(
      10L,
      10L
    ),
    mean = c(
      0,
      0
    ),
    volatility = c(
      0,
      1
    ),
    skewness = c(
      NA_real_,
      0.5
    ),
    excess_kurtosis = c(
      NA_real_,
      1
    ),
    max_abs_z = c(
      NA_real_,
      2
    ),
    n_extreme_3sd = c(
      NA_integer_,
      0L
    ),
    extreme_share_3sd = c(
      NA_real_,
      0
    )
  )

  summary <- summarize_marginal_diagnostics(
    diagnostics
  )

  expect_identical(
    summary$n_assets,
    2L
  )

  expect_identical(
    summary$n_undefined,
    1L
  )

  expect_equal(
    summary$median_abs_skewness,
    0.5
  )

  expect_equal(
    summary$max_abs_excess_kurtosis,
    1
  )

  expect_identical(
    summary$n_extreme_3sd,
    0L
  )
})


test_that("temporal summary aggregates return and squared-return diagnostics", {
  fit <- make_diagnostics_method_fit()

  temporal <- summarize_temporal_diagnostics(
    fit$diagnostics$temporal_dependence
  )

  expect_s3_class(
    temporal,
    "tbl_df"
  )

  expect_identical(
    temporal$n_assets,
    2L
  )

  expect_identical(
    temporal$max_lag,
    5L
  )

  expect_true(
    temporal$n_returns_available >= 0L
  )

  expect_true(
    temporal$n_returns_available <=
      temporal$n_assets
  )

  expect_true(
    temporal$returns_median_max_abs_autocorrelation >= 0
  )

  expect_true(
    temporal$returns_max_abs_autocorrelation >=
      temporal$returns_median_max_abs_autocorrelation
  )

  expect_equal(
    temporal$ljung_box_reference_level,
    0.05
  )
})


test_that("temporal summary counts Ljung-Box evidence descriptively", {
  diagnostics <- tibble::tibble(
    asset = c(
      "asset_a",
      "asset_b",
      "asset_c"
    ),
    n_obs = rep(100L, 3),
    max_lag = rep(10L, 3),
    returns_available = rep(TRUE, 3),
    returns_reason = rep(NA_character_, 3),
    lag1_autocorrelation = c(
      0.1,
      0.2,
      0.3
    ),
    max_abs_autocorrelation = c(
      0.1,
      0.2,
      0.3
    ),
    max_abs_autocorrelation_lag = c(
      1L,
      2L,
      3L
    ),
    ljung_box_statistic = c(
      1,
      2,
      3
    ),
    ljung_box_p_value = c(
      0.01,
      0.20,
      0.03
    ),
    squared_available = rep(TRUE, 3),
    squared_reason = rep(NA_character_, 3),
    squared_lag1_autocorrelation = c(
      0.2,
      0.3,
      0.4
    ),
    squared_max_abs_autocorrelation = c(
      0.2,
      0.3,
      0.4
    ),
    squared_max_abs_autocorrelation_lag = c(
      1L,
      2L,
      3L
    ),
    squared_ljung_box_statistic = c(
      2,
      3,
      4
    ),
    squared_ljung_box_p_value = c(
      0.10,
      0.02,
      0.01
    )
  )

  summary <- summarize_temporal_diagnostics(
    diagnostics
  )

  expect_identical(
    summary$n_returns_ljung_box,
    3L
  )

  expect_identical(
    summary$n_returns_ljung_box_below_reference,
    2L
  )

  expect_equal(
    summary$returns_ljung_box_share_below_reference,
    2 / 3
  )

  expect_identical(
    summary$n_squared_ljung_box,
    3L
  )

  expect_identical(
    summary$n_squared_ljung_box_below_reference,
    2L
  )

  expect_equal(
    summary$squared_ljung_box_share_below_reference,
    2 / 3
  )
})


test_that("safe diagnostic aggregators return NA for empty inputs", {
  expect_true(
    is.na(
      safe_mean(numeric())
    )
  )

  expect_true(
    is.na(
      safe_median(numeric())
    )
  )

  expect_true(
    is.na(
      safe_max(numeric())
    )
  )
})


test_that("summary.rba_diagnostics returns a structured object", {
  fit <- make_diagnostics_method_fit()

  result <- summary(
    fit$diagnostics
  )

  expect_s3_class(
    result,
    "summary_rba_diagnostics"
  )

  expect_identical(
    names(result),
    c(
      "marginal",
      "multivariate",
      "multivariate_available",
      "multivariate_reason",
      "temporal",
      "covariance_conditioning"
    )
  )

  expect_s3_class(
    result$marginal,
    "tbl_df"
  )

  expect_s3_class(
    result$multivariate,
    "tbl_df"
  )

  expect_s3_class(
    result$temporal,
    "tbl_df"
  )

  expect_s3_class(
    result$covariance_conditioning,
    "tbl_df"
  )
})


test_that("diagnostics summary preserves multivariate availability", {
  fit <- make_diagnostics_method_fit()

  result <- summary(
    fit$diagnostics
  )

  expect_true(
    result$multivariate_available
  )

  expect_true(
    is.na(
      result$multivariate_reason
    )
  )
})


test_that("diagnostics summary preserves unavailable multivariate reason", {
  fit <- make_unavailable_diagnostics_method_fit()

  result <- summary(
    fit$diagnostics
  )

  expect_false(
    result$multivariate_available
  )

  expect_identical(
    result$multivariate_reason,
    "sample_covariance_not_positive_definite"
  )
})


test_that("diagnostic conditioning rows are selected correctly", {
  fit <- make_diagnostics_method_fit()

  sample_row <- diagnostic_conditioning_row(
    diagnostics =
      fit$diagnostics$covariance_conditioning,
    source = "sample"
  )

  posterior_row <- diagnostic_conditioning_row(
    diagnostics =
      fit$diagnostics$covariance_conditioning,
    source = "posterior"
  )

  expect_identical(
    sample_row$source,
    "sample"
  )

  expect_identical(
    posterior_row$source,
    "posterior"
  )
})


test_that("diagnostic conditioning row requires exactly one match", {
  fit <- make_diagnostics_method_fit()

  expect_error(
    diagnostic_conditioning_row(
      diagnostics =
        fit$diagnostics$covariance_conditioning,
      source = "missing"
    ),
    "exactly one"
  )
})


test_that("print.rba_diagnostics reports all diagnostic sections", {
  fit <- make_diagnostics_method_fit()

  output <- capture.output(
    returned <- print(
      fit$diagnostics
    )
  )

  output <- paste(
    output,
    collapse = "\n"
  )

  expect_match(
    output,
    "<rba_diagnostics>",
    fixed = TRUE
  )

  expect_match(
    output,
    "Marginal distribution",
    fixed = TRUE
  )

  expect_match(
    output,
    "Multivariate distribution",
    fixed = TRUE
  )

  expect_match(
    output,
    "Temporal dependence",
    fixed = TRUE
  )

  expect_match(
    output,
    "Covariance conditioning",
    fixed = TRUE
  )

  expect_match(
    output,
    "QQ correlation",
    fixed = TRUE
  )

  expect_match(
    output,
    "Median max |ACF|",
    fixed = TRUE
  )

  expect_match(
    output,
    "Ljung-Box p < 5%",
    fixed = TRUE
  )

  expect_match(
    output,
    "Sample condition number",
    fixed = TRUE
  )

  expect_match(
    output,
    "Posterior condition number",
    fixed = TRUE
  )

  expect_identical(
    returned,
    fit$diagnostics
  )
})


test_that("print.rba_diagnostics handles unavailable multivariate diagnostic", {
  fit <- make_unavailable_diagnostics_method_fit()

  output <- capture.output(
    print(
      fit$diagnostics
    )
  )

  output <- paste(
    output,
    collapse = "\n"
  )

  expect_match(
    output,
    "Available:                  no",
    fixed = TRUE
  )

  expect_match(
    output,
    "sample_covariance_not_positive_definite",
    fixed = TRUE
  )
})


test_that("print.summary_rba_diagnostics reports all diagnostic blocks", {
  fit <- make_diagnostics_method_fit()

  diagnostics_summary <- summary(
    fit$diagnostics
  )

  output <- capture.output(
    returned <- print(
      diagnostics_summary
    )
  )

  output <- paste(
    output,
    collapse = "\n"
  )

  expect_match(
    output,
    "<summary_rba_diagnostics>",
    fixed = TRUE
  )

  expect_match(
    output,
    "Marginal distribution",
    fixed = TRUE
  )

  expect_match(
    output,
    "Multivariate distribution",
    fixed = TRUE
  )

  expect_match(
    output,
    "Temporal dependence",
    fixed = TRUE
  )

  expect_match(
    output,
    "Covariance conditioning",
    fixed = TRUE
  )

  expect_identical(
    returned,
    diagnostics_summary
  )
})


test_that("diagnostic number formatting handles finite and infinite values", {
  expect_identical(
    format_diagnostic_number(
      1.23456,
      digits = 4
    ),
    "1.235"
  )

  expect_identical(
    format_diagnostic_number(
      Inf
    ),
    "Inf"
  )

  expect_identical(
    format_diagnostic_number(
      NA_real_
    ),
    "NA"
  )
})


test_that("diagnostic percentage formatting is intuitive", {
  expect_identical(
    format_diagnostic_percentage(
      0.01
    ),
    "1%"
  )

  expect_identical(
    format_diagnostic_percentage(
      0.125
    ),
    "12.5%"
  )

  expect_identical(
    format_diagnostic_percentage(
      NA_real_
    ),
    "NA"
  )
})


test_that("diagnostic fraction formatting is intuitive", {
  expect_identical(
    format_diagnostic_fraction(
      2L,
      10L
    ),
    "2/10"
  )

  expect_identical(
    format_diagnostic_fraction(
      NA_integer_,
      10L
    ),
    "NA"
  )

  expect_identical(
    format_diagnostic_fraction(
      0L,
      0L
    ),
    "NA"
  )
})
