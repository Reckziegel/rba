make_fit_returns <- function() {
  matrix(
    c(
      0.01, 0.02,
      0.03, 0.01,
      0.02, 0.04,
      0.05, 0.03
    ),
    nrow = 4,
    byrow = TRUE,
    dimnames = list(
      NULL,
      c(
        "asset_a",
        "asset_b"
      )
    )
  )
}


make_fit_prior <- function(
    mean_weight = 0.5,
    covariance_weight = 0.5
) {
  asset_names <- c(
    "asset_a",
    "asset_b"
  )

  covariance <- matrix(
    c(
      0.04, 0.01,
      0.01, 0.09
    ),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(
      asset_names,
      asset_names
    )
  )

  rba_prior(
    mean = c(
      asset_a = 0.02,
      asset_b = 0.01
    ),
    covariance = covariance,
    mean_weight = mean_weight,
    covariance_weight = covariance_weight
  )
}


test_that("rba_fit() creates an rba_fit object", {
  returns <- make_fit_returns()
  prior <- make_fit_prior()

  fit <- rba_fit(
    returns = returns,
    prior = prior
  )

  expect_s3_class(
    fit,
    "rba_fit"
  )

  expect_identical(
    names(fit),
    c(
      "data",
      "sample",
      "prior",
      "posterior",
      "diagnostics",
      "metadata"
    )
  )
})


test_that("rba_fit() stores normalized return data", {
  returns <- make_fit_returns()
  prior <- make_fit_prior()

  fit <- rba_fit(
    returns = returns,
    prior = prior
  )

  expect_true(
    is.matrix(fit$data)
  )

  expect_equal(
    fit$data,
    returns
  )
})


test_that("rba_fit() computes sample statistics correctly", {
  returns <- make_fit_returns()
  prior <- make_fit_prior()

  fit <- rba_fit(
    returns = returns,
    prior = prior
  )

  expected <- compute_sample_statistics(
    returns
  )

  expect_equal(
    fit$sample,
    expected
  )
})


test_that("rba_fit() computes the NIW posterior correctly", {
  returns <- make_fit_returns()
  prior <- make_fit_prior()

  fit <- rba_fit(
    returns = returns,
    prior = prior
  )

  expected <- compute_niw_posterior(
    sample_mean = fit$sample$mean,
    sample_covariance = fit$sample$covariance,
    n_obs = fit$sample$n_obs,
    prior = prior
  )

  expect_equal(
    fit$posterior,
    expected
  )
})


test_that("rba_fit() records the probabilistic model", {
  returns <- make_fit_returns()
  prior <- make_fit_prior()

  fit <- rba_fit(
    returns = returns,
    prior = prior
  )

  expect_identical(
    fit$metadata$distribution,
    "multivariate_normal"
  )

  expect_identical(
    fit$metadata$dynamics,
    "iid"
  )
})


test_that("rba_fit() stores model diagnostics", {
  returns <- make_fit_returns()
  prior <- make_fit_prior()

  fit <- rba_fit(
    returns = returns,
    prior = prior
  )

  expect_type(
    fit$diagnostics,
    "list"
  )

  expect_named(
    fit$diagnostics,
    c(
      "marginal_distribution",
      "multivariate_distribution",
      "temporal_dependence",
      "covariance_conditioning"
    )
  )

  expect_s3_class(
    fit$diagnostics$marginal_distribution,
    "tbl_df"
  )

  expect_type(
    fit$diagnostics$multivariate_distribution,
    "list"
  )

  expect_s3_class(
    fit$diagnostics$temporal_dependence,
    "tbl_df"
  )

  expect_s3_class(
    fit$diagnostics$covariance_conditioning,
    "tbl_df"
  )
})


test_that("rba_fit() accepts numeric data frames", {
  returns <- make_fit_returns()

  returns_df <- data.frame(
    asset_a = returns[, "asset_a"],
    asset_b = returns[, "asset_b"]
  )

  prior <- make_fit_prior()

  fit_matrix <- rba_fit(
    returns = returns,
    prior = prior
  )

  fit_df <- rba_fit(
    returns = returns_df,
    prior = prior
  )

  expect_true(
    is.matrix(fit_df$data)
  )

  expect_equal(
    fit_df$sample,
    fit_matrix$sample
  )

  expect_equal(
    fit_df$posterior,
    fit_matrix$posterior
  )

  expect_equal(
    fit_df$diagnostics,
    fit_matrix$diagnostics
  )
})


test_that("rba_fit() requires an rba_prior object", {
  returns <- make_fit_returns()

  expect_error(
    rba_fit(
      returns = returns,
      prior = list()
    ),
    "rba_prior"
  )
})


test_that("rba_fit() rejects different numbers of assets", {
  returns <- matrix(
    rnorm(30),
    nrow = 10,
    ncol = 3,
    dimnames = list(
      NULL,
      c(
        "asset_a",
        "asset_b",
        "asset_c"
      )
    )
  )

  prior <- make_fit_prior()

  expect_error(
    rba_fit(
      returns = returns,
      prior = prior
    ),
    "different numbers of assets"
  )
})


test_that("rba_fit() rejects inconsistent asset names", {
  returns <- make_fit_returns()

  colnames(returns) <- c(
    "asset_b",
    "asset_a"
  )

  prior <- make_fit_prior()

  expect_error(
    rba_fit(
      returns = returns,
      prior = prior
    ),
    "same names in the same order"
  )
})


test_that("prior names are propagated to unnamed return data", {
  returns <- unname(
    make_fit_returns()
  )

  prior <- make_fit_prior()

  fit <- rba_fit(
    returns = returns,
    prior = prior
  )

  asset_names <- names(
    prior$mean
  )

  expect_identical(
    colnames(fit$data),
    asset_names
  )

  expect_identical(
    names(fit$sample$mean),
    asset_names
  )

  expect_identical(
    names(fit$posterior$mean),
    asset_names
  )

  expect_identical(
    fit$diagnostics$marginal_distribution$asset,
    asset_names
  )

  expect_identical(
    fit$diagnostics$temporal_dependence$asset,
    asset_names
  )
})


test_that("return names are propagated to an unnamed prior", {
  returns <- make_fit_returns()

  named_prior <- make_fit_prior()

  prior <- rba_prior(
    mean = unname(
      named_prior$mean
    ),
    covariance = unname(
      named_prior$covariance
    ),
    mean_weight = named_prior$mean_weight,
    covariance_weight = named_prior$covariance_weight
  )

  fit <- rba_fit(
    returns = returns,
    prior = prior
  )

  asset_names <- colnames(
    returns
  )

  expect_identical(
    names(fit$prior$mean),
    asset_names
  )

  expect_identical(
    rownames(fit$prior$covariance),
    asset_names
  )

  expect_identical(
    colnames(fit$prior$covariance),
    asset_names
  )
})


test_that("rba_fit() does not modify the original prior", {
  returns <- make_fit_returns()

  named_prior <- make_fit_prior()

  prior <- rba_prior(
    mean = unname(
      named_prior$mean
    ),
    covariance = unname(
      named_prior$covariance
    ),
    mean_weight = 0.5,
    covariance_weight = 0.5
  )

  rba_fit(
    returns = returns,
    prior = prior
  )

  expect_null(
    names(prior$mean)
  )

  expect_null(
    dimnames(prior$covariance)
  )
})


test_that("posterior mean reflects the requested prior weight", {
  returns <- make_fit_returns()

  prior <- make_fit_prior(
    mean_weight = 0.8,
    covariance_weight = 0.5
  )

  fit <- rba_fit(
    returns = returns,
    prior = prior
  )

  expected <- 0.8 * prior$mean +
    0.2 * fit$sample$mean

  expect_equal(
    fit$posterior$mean,
    expected
  )
})


test_that("invalid Wishart strength is detected during fit", {
  n_assets <- 5L

  asset_names <- paste0(
    "asset_",
    seq_len(n_assets)
  )

  returns <- matrix(
    seq_len(10) / 100,
    nrow = 2,
    ncol = n_assets,
    dimnames = list(
      NULL,
      asset_names
    )
  )

  covariance <- diag(
    n_assets
  )

  dimnames(covariance) <- list(
    asset_names,
    asset_names
  )

  prior <- rba_prior(
    mean = stats::setNames(
      rep(0, n_assets),
      asset_names
    ),
    covariance = covariance,
    mean_weight = 0.5,
    covariance_weight = 0.5
  )

  expect_error(
    rba_fit(
      returns = returns,
      prior = prior
    ),
    "Covariance prior weight is too small"
  )
})


test_that("invalid return values are rejected through rba_fit()", {
  returns <- make_fit_returns()

  returns[1, 1] <- NA_real_

  prior <- make_fit_prior()

  expect_error(
    rba_fit(
      returns = returns,
      prior = prior
    ),
    "finite values"
  )
})


test_that("permuting assets only permutes fitted parameters", {
  returns <- make_fit_returns()
  prior <- make_fit_prior()

  fit <- rba_fit(
    returns = returns,
    prior = prior
  )

  permutation <- c(
    "asset_b",
    "asset_a"
  )

  permuted_prior <- rba_prior(
    mean = prior$mean[
      permutation
    ],
    covariance = prior$covariance[
      permutation,
      permutation,
      drop = FALSE
    ],
    mean_weight = prior$mean_weight,
    covariance_weight = prior$covariance_weight
  )

  permuted_fit <- rba_fit(
    returns = returns[
      ,
      permutation,
      drop = FALSE
    ],
    prior = permuted_prior
  )

  expect_equal(
    permuted_fit$sample$mean,
    fit$sample$mean[
      permutation
    ]
  )

  expect_equal(
    permuted_fit$sample$covariance,
    fit$sample$covariance[
      permutation,
      permutation,
      drop = FALSE
    ]
  )

  expect_equal(
    permuted_fit$posterior$mean,
    fit$posterior$mean[
      permutation
    ]
  )

  expect_equal(
    permuted_fit$posterior$covariance,
    fit$posterior$covariance[
      permutation,
      permutation,
      drop = FALSE
    ]
  )
})


test_that("unnamed fit remains valid and internally consistent", {
  returns <- unname(
    make_fit_returns()
  )

  named_prior <- make_fit_prior()

  prior <- rba_prior(
    mean = unname(
      named_prior$mean
    ),
    covariance = unname(
      named_prior$covariance
    ),
    mean_weight = 0.5,
    covariance_weight = 0.5
  )

  fit <- rba_fit(
    returns = returns,
    prior = prior
  )

  expect_null(
    colnames(fit$data)
  )

  expect_null(
    names(fit$sample$mean)
  )

  expect_null(
    names(fit$prior$mean)
  )

  expect_null(
    names(fit$posterior$mean)
  )

  expect_identical(
    fit$diagnostics$marginal_distribution$asset,
    c(
      "asset_1",
      "asset_2"
    )
  )

  expect_identical(
    fit$diagnostics$temporal_dependence$asset,
    c(
      "asset_1",
      "asset_2"
    )
  )
})


test_that("fit_prior_information() resolves prior information correctly", {
  returns <- make_fit_returns()

  prior <- make_fit_prior(
    mean_weight = 0.8,
    covariance_weight = 0.6
  )

  fit <- rba_fit(
    returns = returns,
    prior = prior
  )

  info <- fit_prior_information(
    fit
  )

  expect_equal(
    info$mean$prior_weight,
    0.8
  )

  expect_equal(
    info$mean$sample_weight,
    0.2
  )

  expect_equal(
    info$mean$prior_strength,
    16
  )

  expect_equal(
    info$mean$posterior_strength,
    20
  )

  expect_equal(
    info$covariance$prior_weight,
    0.6
  )

  expect_equal(
    info$covariance$sample_weight,
    0.4
  )

  expect_equal(
    info$covariance$prior_strength,
    6
  )

  expect_equal(
    info$covariance$posterior_strength,
    10
  )
})


test_that("fit prior strengths agree with posterior NIW parameters", {
  returns <- make_fit_returns()

  prior <- make_fit_prior(
    mean_weight = 0.8,
    covariance_weight = 0.6
  )

  fit <- rba_fit(
    returns = returns,
    prior = prior
  )

  info <- fit_prior_information(
    fit
  )

  expect_equal(
    info$mean$posterior_strength,
    fit$posterior$mean_strength
  )

  expect_equal(
    info$covariance$posterior_strength,
    fit$posterior$covariance_strength
  )
})


test_that("fit_mean_summary() contains prior sample and posterior means", {
  returns <- make_fit_returns()
  prior <- make_fit_prior()

  fit <- rba_fit(
    returns = returns,
    prior = prior
  )

  mean_summary <- fit_mean_summary(
    fit
  )

  expect_identical(
    names(mean_summary),
    c(
      "asset",
      "prior",
      "sample",
      "posterior"
    )
  )

  expect_identical(
    mean_summary$asset,
    c(
      "asset_a",
      "asset_b"
    )
  )

  expect_equal(
    mean_summary$prior,
    unname(
      fit$prior$mean
    )
  )

  expect_equal(
    mean_summary$sample,
    unname(
      fit$sample$mean
    )
  )

  expect_equal(
    mean_summary$posterior,
    unname(
      fit$posterior$mean
    )
  )
})


test_that("fit_mean_summary() creates labels for unnamed assets", {
  returns <- unname(
    make_fit_returns()
  )

  named_prior <- make_fit_prior()

  prior <- rba_prior(
    mean = unname(
      named_prior$mean
    ),
    covariance = unname(
      named_prior$covariance
    ),
    mean_weight = 0.5,
    covariance_weight = 0.5
  )

  fit <- rba_fit(
    returns = returns,
    prior = prior
  )

  mean_summary <- fit_mean_summary(
    fit
  )

  expect_identical(
    mean_summary$asset,
    c(
      "asset_1",
      "asset_2"
    )
  )
})


test_that("summary.rba_fit() creates a structured summary object", {
  returns <- make_fit_returns()

  prior <- make_fit_prior(
    mean_weight = 0.8,
    covariance_weight = 0.6
  )

  fit <- rba_fit(
    returns = returns,
    prior = prior
  )

  result <- summary(
    fit
  )

  expect_s3_class(
    result,
    "summary_rba_fit"
  )

  expect_identical(
    names(result),
    c(
      "n_assets",
      "n_obs",
      "observations_per_asset",
      "distribution",
      "dynamics",
      "prior_information",
      "means",
      "diagnostics"
    )
  )

  expect_identical(
    result$n_assets,
    2L
  )

  expect_identical(
    result$n_obs,
    4L
  )

  expect_equal(
    result$observations_per_asset,
    2
  )

  expect_identical(
    result$distribution,
    "multivariate_normal"
  )

  expect_identical(
    result$dynamics,
    "iid"
  )
})


test_that("summary.rba_fit() reports diagnostic availability", {
  returns <- make_fit_returns()
  prior <- make_fit_prior()

  fit <- rba_fit(
    returns = returns,
    prior = prior
  )

  result <- summary(
    fit
  )

  expect_identical(
    result$diagnostics$marginal_distribution,
    "available"
  )

  expect_identical(
    result$diagnostics$temporal_dependence,
    "available"
  )

  expect_identical(
    result$diagnostics$covariance_conditioning,
    "available"
  )

  expect_true(
    result$diagnostics$multivariate_distribution %in%
      c(
        "available",
        "unavailable"
      )
  )
})


test_that("print.summary_rba_fit() reports diagnostic availability", {
  returns <- make_fit_returns()
  prior <- make_fit_prior()

  fit <- rba_fit(
    returns = returns,
    prior = prior
  )

  fit_summary <- summary(
    fit
  )

  output <- capture.output(
    print(fit_summary)
  )

  output <- paste(
    output,
    collapse = "\n"
  )

  expect_match(
    output,
    "Diagnostics",
    fixed = TRUE
  )

  expect_match(
    output,
    "Marginal distribution:     available",
    fixed = TRUE
  )

  expect_match(
    output,
    "Multivariate distribution: available",
    fixed = TRUE
  )

  expect_match(
    output,
    "Temporal dependence:       available",
    fixed = TRUE
  )

  expect_match(
    output,
    "Covariance conditioning:   available",
    fixed = TRUE
  )

  expect_match(
    output,
    "Use rba_diagnostics() for details.",
    fixed = TRUE
  )
})


test_that("summary.rba_fit() reports unavailable multivariate diagnostics", {
  n_assets <- 3L

  asset_names <- paste0(
    "asset_",
    seq_len(n_assets)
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
    n_assets
  )

  dimnames(covariance) <- list(
    asset_names,
    asset_names
  )

  prior <- rba_prior(
    mean = stats::setNames(
      rep(0, n_assets),
      asset_names
    ),
    covariance = covariance,
    mean_weight = 0.5,
    covariance_weight = 0.8
  )

  fit <- rba_fit(
    returns = returns,
    prior = prior
  )

  result <- summary(
    fit
  )

  expect_identical(
    result$diagnostics$multivariate_distribution,
    "unavailable"
  )

  output <- capture.output(
    print(result)
  )

  output <- paste(
    output,
    collapse = "\n"
  )

  expect_match(
    output,
    "Multivariate distribution: unavailable",
    fixed = TRUE
  )
})


test_that("summary.rba_fit() reports unavailable temporal diagnostics", {
  asset_names <- c(
    "asset_a",
    "asset_b"
  )

  returns <- matrix(
    c(
      0.01,
      0.02
    ),
    nrow = 1,
    dimnames = list(
      NULL,
      asset_names
    )
  )

  covariance <- diag(
    2
  )

  dimnames(covariance) <- list(
    asset_names,
    asset_names
  )

  prior <- rba_prior(
    mean = stats::setNames(
      rep(0, 2),
      asset_names
    ),
    covariance = covariance,
    mean_weight = 0.5,
    covariance_weight = 0.8
  )

  fit <- rba_fit(
    returns = returns,
    prior = prior
  )

  result <- summary(
    fit
  )

  expect_identical(
    result$diagnostics$temporal_dependence,
    "unavailable"
  )

  output <- capture.output(
    print(result)
  )

  output <- paste(
    output,
    collapse = "\n"
  )

  expect_match(
    output,
    "Temporal dependence:       unavailable",
    fixed = TRUE
  )
})


test_that("summary means reproduce fitted values", {
  returns <- make_fit_returns()
  prior <- make_fit_prior()

  fit <- rba_fit(
    returns = returns,
    prior = prior
  )

  result <- summary(
    fit
  )

  expect_equal(
    result$means$prior,
    unname(
      fit$prior$mean
    )
  )

  expect_equal(
    result$means$sample,
    unname(
      fit$sample$mean
    )
  )

  expect_equal(
    result$means$posterior,
    unname(
      fit$posterior$mean
    )
  )
})


test_that("print.rba_fit() is concise and returns invisibly", {
  returns <- make_fit_returns()

  prior <- make_fit_prior(
    mean_weight = 0.8,
    covariance_weight = 0.6
  )

  fit <- rba_fit(
    returns = returns,
    prior = prior
  )

  output <- capture.output(
    returned <- print(
      fit
    )
  )

  output <- paste(
    output,
    collapse = "\n"
  )

  expect_match(
    output,
    "<rba_fit>",
    fixed = TRUE
  )

  expect_match(
    output,
    "Assets:             2",
    fixed = TRUE
  )

  expect_match(
    output,
    "Observations:       4",
    fixed = TRUE
  )

  expect_match(
    output,
    "multivariate normal",
    fixed = TRUE
  )

  expect_match(
    output,
    "80% prior / 20% data",
    fixed = TRUE
  )

  expect_match(
    output,
    "60% prior / 40% data (relative)",
    fixed = TRUE
  )

  expect_identical(
    returned,
    fit
  )
})


test_that("print.summary_rba_fit() reports resolved prior strengths", {
  returns <- make_fit_returns()

  prior <- make_fit_prior(
    mean_weight = 0.8,
    covariance_weight = 0.6
  )

  fit <- rba_fit(
    returns = returns,
    prior = prior
  )

  fit_summary <- summary(
    fit
  )

  output <- capture.output(
    returned <- print(
      fit_summary
    )
  )

  output <- paste(
    output,
    collapse = "\n"
  )

  expect_match(
    output,
    "<summary_rba_fit>",
    fixed = TRUE
  )

  expect_match(
    output,
    "Prior information",
    fixed = TRUE
  )

  expect_match(
    output,
    "Prior strength:     16 pseudo-observations",
    fixed = TRUE
  )

  expect_match(
    output,
    "Posterior strength: 20",
    fixed = TRUE
  )

  expect_match(
    output,
    "Prior strength:     6 pseudo-observations",
    fixed = TRUE
  )

  expect_match(
    output,
    "Posterior strength: 10",
    fixed = TRUE
  )

  expect_match(
    output,
    "Expected returns",
    fixed = TRUE
  )

  expect_identical(
    returned,
    fit_summary
  )
})


test_that("summary object does not duplicate covariance matrices", {
  returns <- make_fit_returns()
  prior <- make_fit_prior()

  fit <- rba_fit(
    returns = returns,
    prior = prior
  )

  result <- summary(
    fit
  )

  expect_false(
    "sample_covariance" %in%
      names(result)
  )

  expect_false(
    "prior_covariance" %in%
      names(result)
  )

  expect_false(
    "posterior_covariance" %in%
      names(result)
  )
})


test_that("format_mean_summary() preserves asset information", {
  returns <- make_fit_returns()
  prior <- make_fit_prior()

  fit <- rba_fit(
    returns = returns,
    prior = prior
  )

  mean_summary <- fit_mean_summary(
    fit
  )

  formatted <- format_mean_summary(
    mean_summary,
    digits = 4
  )

  expect_identical(
    names(formatted),
    c(
      "Asset",
      "Prior",
      "Sample",
      "Posterior"
    )
  )

  expect_identical(
    formatted$Asset,
    mean_summary$asset
  )
})
