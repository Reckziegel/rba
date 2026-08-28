make_diagnostic_fit <- function() {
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

  prior_covariance <- diag(
    3
  )

  dimnames(prior_covariance) <- list(
    asset_names,
    asset_names
  )

  prior <- rba_prior(
    mean = stats::setNames(
      rep(0, 3),
      asset_names
    ),
    covariance = prior_covariance,
    mean_weight = 0.5,
    covariance_weight = 0.8
  )

  rba_fit(
    returns = returns,
    prior = prior
  )
}


make_full_rank_diagnostic_fit <- function() {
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


make_accessor_fit <- function(
    full_rank = TRUE
) {
  if (full_rank) {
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
      covariance_weight = 0.5
    )
  } else {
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
  }

  rba_fit(
    returns = returns,
    prior = prior
  )
}


test_that("rba_diagnostics() extracts model diagnostics", {
  fit <- make_accessor_fit()

  diagnostics <- rba_diagnostics(
    fit
  )

  expect_s3_class(
    diagnostics,
    "rba_diagnostics"
  )

  expect_identical(
    diagnostics,
    fit$diagnostics
  )
})


test_that("rba_diagnostics() preserves all diagnostic components", {
  fit <- make_accessor_fit()

  diagnostics <- rba_diagnostics(
    fit
  )

  expect_named(
    diagnostics,
    c(
      "marginal_distribution",
      "multivariate_distribution",
      "temporal_dependence",
      "covariance_conditioning"
    )
  )
})


test_that("rba_diagnostics() preserves multivariate availability", {
  fit <- make_accessor_fit(
    full_rank = TRUE
  )

  diagnostics <- rba_diagnostics(
    fit
  )

  expect_true(
    diagnostics$multivariate_distribution$available
  )
})


test_that("rba_diagnostics() preserves unavailable diagnostics", {
  fit <- make_accessor_fit(
    full_rank = FALSE
  )

  diagnostics <- rba_diagnostics(
    fit
  )

  expect_false(
    diagnostics$multivariate_distribution$available
  )

  expect_identical(
    diagnostics$multivariate_distribution$reason,
    "sample_covariance_not_positive_definite"
  )
})


test_that("rba_diagnostics() rejects non-rba_fit objects", {
  expect_error(
    rba_diagnostics(
      list()
    ),
    "rba_fit"
  )

  expect_error(
    rba_diagnostics(
      matrix(1)
    ),
    "rba_fit"
  )
})


test_that("rba_diagnostics() works naturally with summary", {
  fit <- make_accessor_fit()

  diagnostics_summary <- summary(
    rba_diagnostics(fit)
  )

  expect_s3_class(
    diagnostics_summary,
    "summary_rba_diagnostics"
  )
})


test_that("rba_diagnostics() works naturally with print", {
  fit <- make_accessor_fit()

  output <- capture.output(
    returned <- print(
      rba_diagnostics(fit)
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

  expect_identical(
    returned,
    fit$diagnostics
  )
})


test_that("conditioning diagnostics recover known eigenvalue properties", {
  covariance <- diag(
    c(4, 2, 1)
  )

  diagnostics <- compute_covariance_conditioning(
    covariance = covariance,
    n_obs = 100
  )

  expect_equal(
    diagnostics$min_eigenvalue,
    1
  )

  expect_equal(
    diagnostics$max_eigenvalue,
    4
  )

  expect_identical(
    diagnostics$rank,
    3L
  )

  expect_identical(
    diagnostics$rank_deficiency,
    0L
  )

  expect_true(
    diagnostics$full_rank
  )

  expect_true(
    diagnostics$positive_semidefinite
  )

  expect_true(
    diagnostics$positive_definite
  )

  expect_equal(
    diagnostics$condition_number,
    4
  )
})


test_that("singular covariance is detected", {
  covariance <- matrix(
    c(
      1, 1,
      1, 1
    ),
    nrow = 2
  )

  diagnostics <- compute_covariance_conditioning(
    covariance = covariance,
    n_obs = 100
  )

  expect_identical(
    diagnostics$rank,
    1L
  )

  expect_identical(
    diagnostics$rank_deficiency,
    1L
  )

  expect_false(
    diagnostics$full_rank
  )

  expect_true(
    diagnostics$positive_semidefinite
  )

  expect_false(
    diagnostics$positive_definite
  )

  expect_true(
    is.infinite(
      diagnostics$condition_number
    )
  )
})


test_that("zero covariance has rank zero", {
  covariance <- matrix(
    0,
    nrow = 2,
    ncol = 2
  )

  diagnostics <- compute_covariance_conditioning(
    covariance = covariance,
    n_obs = 1
  )

  expect_identical(
    diagnostics$rank,
    0L
  )

  expect_identical(
    diagnostics$rank_deficiency,
    2L
  )

  expect_true(
    diagnostics$positive_semidefinite
  )

  expect_false(
    diagnostics$positive_definite
  )

  expect_true(
    is.infinite(
      diagnostics$condition_number
    )
  )
})


test_that("condition number is invariant to positive scaling", {
  covariance <- matrix(
    c(
      4, 1,
      1, 2
    ),
    nrow = 2
  )

  original <- compute_covariance_conditioning(
    covariance = covariance,
    n_obs = 100
  )

  scaled <- compute_covariance_conditioning(
    covariance = 1000 * covariance,
    n_obs = 100
  )

  expect_equal(
    scaled$condition_number,
    original$condition_number
  )

  expect_identical(
    scaled$rank,
    original$rank
  )

  expect_identical(
    scaled$positive_definite,
    original$positive_definite
  )
})


test_that("observations per asset is computed correctly", {
  diagnostics <- compute_covariance_conditioning(
    covariance = diag(4),
    n_obs = 100
  )

  expect_equal(
    diagnostics$observations_per_asset,
    25
  )
})


test_that("non-symmetric matrices are rejected", {
  covariance <- matrix(
    c(
      1, 0.5,
      0.2, 1
    ),
    nrow = 2
  )

  expect_error(
    compute_covariance_conditioning(
      covariance = covariance,
      n_obs = 100
    ),
    "symmetric"
  )
})


test_that("non-finite covariance matrices are rejected", {
  covariance <- diag(
    2
  )

  covariance[1, 1] <- Inf

  expect_error(
    compute_covariance_conditioning(
      covariance = covariance,
      n_obs = 100
    ),
    "finite values"
  )
})


test_that("conditioning diagnostics are permutation invariant", {
  covariance <- matrix(
    c(
      4, 1, 0.5,
      1, 3, 0.2,
      0.5, 0.2, 2
    ),
    nrow = 3,
    byrow = TRUE
  )

  original <- compute_covariance_conditioning(
    covariance = covariance,
    n_obs = 100
  )

  permutation <- c(
    3,
    1,
    2
  )

  permuted <- compute_covariance_conditioning(
    covariance = covariance[
      permutation,
      permutation,
      drop = FALSE
    ],
    n_obs = 100
  )

  expect_equal(
    permuted$min_eigenvalue,
    original$min_eigenvalue
  )

  expect_equal(
    permuted$max_eigenvalue,
    original$max_eigenvalue
  )

  expect_equal(
    permuted$condition_number,
    original$condition_number
  )

  expect_identical(
    permuted$rank,
    original$rank
  )
})


test_that("fit diagnostics compare sample and posterior covariance", {
  fit <- make_diagnostic_fit()

  diagnostics <-
    fit$diagnostics$covariance_conditioning

  expect_s3_class(
    diagnostics,
    "tbl_df"
  )

  expect_identical(
    diagnostics$source,
    c(
      "sample",
      "posterior"
    )
  )

  expect_identical(
    diagnostics$n_obs,
    c(
      2L,
      2L
    )
  )

  expect_identical(
    diagnostics$n_assets,
    c(
      3L,
      3L
    )
  )
})


test_that("Bayesian posterior regularizes a singular sample covariance", {
  fit <- make_diagnostic_fit()

  diagnostics <-
    fit$diagnostics$covariance_conditioning

  sample_diagnostics <- diagnostics[
    diagnostics$source == "sample",
  ]

  posterior_diagnostics <- diagnostics[
    diagnostics$source == "posterior",
  ]

  expect_false(
    sample_diagnostics$positive_definite
  )

  expect_true(
    is.infinite(
      sample_diagnostics$condition_number
    )
  )

  expect_true(
    posterior_diagnostics$positive_definite
  )

  expect_true(
    is.finite(
      posterior_diagnostics$condition_number
    )
  )

  expect_identical(
    posterior_diagnostics$rank,
    3L
  )
})


test_that("sample covariance rank reflects limited observations", {
  fit <- make_diagnostic_fit()

  diagnostics <-
    fit$diagnostics$covariance_conditioning

  sample_diagnostics <- diagnostics[
    diagnostics$source == "sample",
  ]

  expect_true(
    sample_diagnostics$rank <
      sample_diagnostics$n_assets
  )

  expect_equal(
    sample_diagnostics$observations_per_asset,
    2 / 3
  )
})


test_that("posterior covariance remains positive definite", {
  fit <- make_diagnostic_fit()

  posterior <- fit$posterior$covariance

  expect_no_error(
    chol(posterior)
  )

  diagnostics <-
    fit$diagnostics$covariance_conditioning

  posterior_diagnostics <- diagnostics[
    diagnostics$source == "posterior",
  ]

  expect_true(
    posterior_diagnostics$positive_definite
  )
})


test_that("marginal diagnostics return one row per asset", {
  returns <- matrix(
    c(
      -2, 1,
      -1, 2,
      0, 3,
      1, 4,
      2, 5
    ),
    nrow = 5,
    byrow = TRUE,
    dimnames = list(
      NULL,
      c(
        "asset_a",
        "asset_b"
      )
    )
  )

  diagnostics <- compute_marginal_distribution(
    returns
  )

  expect_s3_class(
    diagnostics,
    "tbl_df"
  )

  expect_identical(
    diagnostics$asset,
    c(
      "asset_a",
      "asset_b"
    )
  )

  expect_identical(
    diagnostics$n_obs,
    c(
      5L,
      5L
    )
  )
})


test_that("symmetric data have zero skewness", {
  returns <- matrix(
    c(
      -2,
      -1,
      0,
      1,
      2
    ),
    ncol = 1,
    dimnames = list(
      NULL,
      "asset_a"
    )
  )

  diagnostics <- compute_marginal_distribution(
    returns
  )

  expect_equal(
    diagnostics$skewness,
    0,
    tolerance = 1e-14
  )
})


test_that("marginal volatility matches sample covariance diagonal", {
  returns <- matrix(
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

  marginal <- compute_marginal_distribution(
    returns
  )

  sample <- compute_sample_statistics(
    returns
  )

  expect_equal(
    marginal$volatility^2,
    unname(
      diag(sample$covariance)
    )
  )
})


test_that("excess kurtosis follows empirical central moments", {
  returns <- matrix(
    c(
      -2,
      -1,
      0,
      1,
      2
    ),
    ncol = 1
  )

  diagnostics <- compute_marginal_distribution(
    returns
  )

  centered <- returns[, 1] -
    mean(returns[, 1])

  second_moment <- mean(
    centered^2
  )

  fourth_moment <- mean(
    centered^4
  )

  expected <- fourth_moment /
    second_moment^2 - 3

  expect_equal(
    diagnostics$excess_kurtosis,
    expected
  )
})


test_that("positive scaling does not change shape diagnostics", {
  returns <- matrix(
    c(
      -2,
      -1,
      0,
      1,
      4
    ),
    ncol = 1
  )

  original <- compute_marginal_distribution(
    returns
  )

  scaled <- compute_marginal_distribution(
    100 * returns
  )

  expect_equal(
    scaled$skewness,
    original$skewness
  )

  expect_equal(
    scaled$excess_kurtosis,
    original$excess_kurtosis
  )

  expect_equal(
    scaled$max_abs_z,
    original$max_abs_z
  )

  expect_equal(
    scaled$extreme_share_3sd,
    original$extreme_share_3sd
  )
})


test_that("translation does not change shape diagnostics", {
  returns <- matrix(
    c(
      -2,
      -1,
      0,
      1,
      4
    ),
    ncol = 1
  )

  original <- compute_marginal_distribution(
    returns
  )

  shifted <- compute_marginal_distribution(
    returns + 100
  )

  expect_equal(
    shifted$skewness,
    original$skewness
  )

  expect_equal(
    shifted$excess_kurtosis,
    original$excess_kurtosis
  )

  expect_equal(
    shifted$max_abs_z,
    original$max_abs_z
  )
})


test_that("sign reversal reverses skewness only", {
  returns <- matrix(
    c(
      -2,
      -1,
      0,
      1,
      4
    ),
    ncol = 1
  )

  original <- compute_marginal_distribution(
    returns
  )

  reversed <- compute_marginal_distribution(
    -returns
  )

  expect_equal(
    reversed$skewness,
    -original$skewness
  )

  expect_equal(
    reversed$excess_kurtosis,
    original$excess_kurtosis
  )

  expect_equal(
    reversed$max_abs_z,
    original$max_abs_z
  )
})


test_that("extreme observations beyond three standard deviations are counted", {
  returns <- matrix(
    c(
      rep(0, 99),
      10
    ),
    ncol = 1,
    dimnames = list(
      NULL,
      "asset_a"
    )
  )

  diagnostics <- compute_marginal_distribution(
    returns
  )

  expect_identical(
    diagnostics$n_extreme_3sd,
    1L
  )

  expect_equal(
    diagnostics$extreme_share_3sd,
    0.01
  )

  expect_true(
    diagnostics$max_abs_z > 3
  )
})


test_that("constant series have undefined standardized shape diagnostics", {
  returns <- matrix(
    rep(0.01, 10),
    ncol = 1,
    dimnames = list(
      NULL,
      "asset_a"
    )
  )

  diagnostics <- compute_marginal_distribution(
    returns
  )

  expect_equal(
    diagnostics$volatility,
    0
  )

  expect_true(
    is.na(
      diagnostics$skewness
    )
  )

  expect_true(
    is.na(
      diagnostics$excess_kurtosis
    )
  )

  expect_true(
    is.na(
      diagnostics$max_abs_z
    )
  )

  expect_true(
    is.na(
      diagnostics$n_extreme_3sd
    )
  )

  expect_true(
    is.na(
      diagnostics$extreme_share_3sd
    )
  )
})


test_that("unnamed assets receive deterministic diagnostic labels", {
  returns <- matrix(
    rnorm(30),
    nrow = 10,
    ncol = 3
  )

  diagnostics <- compute_marginal_distribution(
    returns
  )

  expect_identical(
    diagnostics$asset,
    c(
      "asset_1",
      "asset_2",
      "asset_3"
    )
  )
})


test_that("marginal diagnostics are invariant to asset permutation", {
  returns <- matrix(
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

  original <- compute_marginal_distribution(
    returns
  )

  permutation <- c(
    "asset_b",
    "asset_a"
  )

  permuted <- compute_marginal_distribution(
    returns[
      ,
      permutation,
      drop = FALSE
    ]
  )

  expected <- original[
    match(
      permutation,
      original$asset
    ),
  ]

  expect_equal(
    permuted$skewness,
    expected$skewness
  )

  expect_equal(
    permuted$excess_kurtosis,
    expected$excess_kurtosis
  )

  expect_equal(
    permuted$max_abs_z,
    expected$max_abs_z
  )
})


test_that("rba_fit() stores all current diagnostic components", {
  fit <- make_diagnostic_fit()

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


test_that("fit marginal diagnostics reproduce direct computation", {
  fit <- make_diagnostic_fit()

  expected <- compute_marginal_distribution(
    fit$data
  )

  expect_equal(
    fit$diagnostics$marginal_distribution,
    expected
  )
})


test_that("fit multivariate diagnostics reproduce direct computation", {
  fit <- make_full_rank_diagnostic_fit()

  expected <- compute_multivariate_distribution(
    returns = fit$data,
    sample = fit$sample
  )

  expect_equal(
    fit$diagnostics$multivariate_distribution,
    expected
  )
})


test_that("fit temporal diagnostics reproduce direct computation", {
  fit <- make_full_rank_diagnostic_fit()

  expected <- compute_temporal_dependence(
    returns = fit$data
  )

  expect_equal(
    fit$diagnostics$temporal_dependence,
    expected
  )
})


test_that("multivariate diagnostics are unavailable when sample covariance is singular", {
  fit <- make_diagnostic_fit()

  diagnostics <-
    fit$diagnostics$multivariate_distribution

  expect_false(
    diagnostics$available
  )

  expect_identical(
    diagnostics$reason,
    "sample_covariance_not_positive_definite"
  )

  expect_true(
    all(
      is.na(
        diagnostics$observations$mahalanobis_sq
      )
    )
  )
})


test_that("multivariate diagnostics are available for full-rank sample covariance", {
  fit <- make_full_rank_diagnostic_fit()

  diagnostics <-
    fit$diagnostics$multivariate_distribution

  expect_true(
    diagnostics$available
  )

  expect_true(
    is.na(
      diagnostics$reason
    )
  )

  expect_true(
    all(
      is.finite(
        diagnostics$observations$mahalanobis_sq
      )
    )
  )

  expect_true(
    is.finite(
      diagnostics$summary$qq_correlation
    )
  )
})


test_that("unavailable multivariate diagnostics do not invalidate the fitted model", {
  fit <- make_diagnostic_fit()

  expect_s3_class(
    fit,
    "rba_fit"
  )

  expect_false(
    fit$diagnostics$multivariate_distribution$available
  )

  posterior_diagnostics <-
    fit$diagnostics$covariance_conditioning[
      fit$diagnostics$covariance_conditioning$source ==
        "posterior",
    ]

  expect_true(
    posterior_diagnostics$positive_definite
  )
})
