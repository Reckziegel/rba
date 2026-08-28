make_multivariate_returns <- function() {
  matrix(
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
      c(
        "asset_a",
        "asset_b"
      )
    )
  )
}


make_multivariate_diagnostic <- function(
    returns = make_multivariate_returns(),
    tail_cutoff = 0.01
) {
  sample <- compute_sample_statistics(
    returns
  )

  compute_multivariate_distribution(
    returns = returns,
    sample = sample,
    tail_cutoff = tail_cutoff
  )
}


test_that("multivariate diagnostic has the expected structure", {
  diagnostics <- make_multivariate_diagnostic()

  expect_type(
    diagnostics,
    "list"
  )

  expect_identical(
    names(diagnostics),
    c(
      "available",
      "reason",
      "observations",
      "summary"
    )
  )

  expect_true(
    diagnostics$available
  )

  expect_true(
    is.na(diagnostics$reason)
  )

  expect_s3_class(
    diagnostics$observations,
    "tbl_df"
  )

  expect_s3_class(
    diagnostics$summary,
    "tbl_df"
  )
})


test_that("multivariate diagnostic returns one row per observation", {
  returns <- make_multivariate_returns()

  diagnostics <- make_multivariate_diagnostic(
    returns
  )

  expect_identical(
    diagnostics$observations$observation,
    seq_len(nrow(returns))
  )

  expect_identical(
    nrow(diagnostics$observations),
    nrow(returns)
  )
})


test_that("observation diagnostics contain the expected columns", {
  diagnostics <- make_multivariate_diagnostic()

  expect_identical(
    names(diagnostics$observations),
    c(
      "observation",
      "mahalanobis_sq",
      "chi_square_quantile",
      "tail_probability"
    )
  )
})


test_that("summary diagnostics contain the expected columns", {
  diagnostics <- make_multivariate_diagnostic()

  expect_identical(
    names(diagnostics$summary),
    c(
      "n_obs",
      "n_assets",
      "reference_df",
      "mean_mahalanobis_sq",
      "expected_mean",
      "max_mahalanobis_sq",
      "qq_correlation",
      "tail_cutoff",
      "n_extreme",
      "extreme_share"
    )
  )
})


test_that("Cholesky Mahalanobis distances reproduce base R", {
  returns <- make_multivariate_returns()

  sample <- compute_sample_statistics(
    returns
  )

  actual <- compute_squared_mahalanobis(
    returns = returns,
    center = sample$mean,
    covariance = sample$covariance
  )

  expected <- stats::mahalanobis(
    x = returns,
    center = sample$mean,
    cov = sample$covariance
  )

  expect_equal(
    actual,
    expected
  )
})


test_that("mean squared Mahalanobis distance equals dimension under MLE covariance", {
  returns <- make_multivariate_returns()

  diagnostics <- make_multivariate_diagnostic(
    returns
  )

  expect_equal(
    diagnostics$summary$mean_mahalanobis_sq,
    ncol(returns),
    tolerance = 1e-12
  )

  expect_equal(
    sum(
      diagnostics$observations$mahalanobis_sq
    ),
    nrow(returns) * ncol(returns),
    tolerance = 1e-12
  )
})


test_that("chi-square reference uses expected plotting positions", {
  returns <- make_multivariate_returns()

  diagnostics <- make_multivariate_diagnostic(
    returns
  )

  n_obs <- nrow(returns)
  n_assets <- ncol(returns)

  probabilities <- (
    seq_len(n_obs) - 0.5
  ) / n_obs

  expected <- stats::qchisq(
    probabilities,
    df = n_assets
  )

  expect_equal(
    sort(
      diagnostics$observations$chi_square_quantile
    ),
    expected
  )
})


test_that("chi-square quantiles follow the ordering of Mahalanobis distances", {
  diagnostics <- make_multivariate_diagnostic()

  observations <- diagnostics$observations

  ordering <- order(
    observations$mahalanobis_sq
  )

  expect_true(
    all(
      diff(
        observations$chi_square_quantile[
          ordering
        ]
      ) > 0
    )
  )
})


test_that("tail probabilities reproduce chi-square reference probabilities", {
  returns <- make_multivariate_returns()

  diagnostics <- make_multivariate_diagnostic(
    returns
  )

  expected <- stats::pchisq(
    diagnostics$observations$mahalanobis_sq,
    df = ncol(returns),
    lower.tail = FALSE
  )

  expect_equal(
    diagnostics$observations$tail_probability,
    expected
  )
})


test_that("tail probabilities remain between zero and one", {
  diagnostics <- make_multivariate_diagnostic()

  tail_probability <-
    diagnostics$observations$tail_probability

  expect_true(
    all(tail_probability >= 0)
  )

  expect_true(
    all(tail_probability <= 1)
  )
})


test_that("QQ correlation is bounded by minus one and one", {
  diagnostics <- make_multivariate_diagnostic()

  qq_correlation <-
    diagnostics$summary$qq_correlation

  expect_true(
    is.finite(qq_correlation)
  )

  expect_true(
    qq_correlation >= -1
  )

  expect_true(
    qq_correlation <= 1
  )
})


test_that("summary maximum reproduces observation maximum", {
  diagnostics <- make_multivariate_diagnostic()

  expect_equal(
    diagnostics$summary$max_mahalanobis_sq,
    max(
      diagnostics$observations$mahalanobis_sq
    )
  )
})


test_that("extreme count follows the requested tail cutoff", {
  diagnostics <- make_multivariate_diagnostic(
    tail_cutoff = 0.20
  )

  expected <- sum(
    diagnostics$observations$tail_probability <
      0.20
  )

  expect_identical(
    diagnostics$summary$n_extreme,
    as.integer(expected)
  )

  expect_equal(
    diagnostics$summary$extreme_share,
    expected /
      nrow(diagnostics$observations)
  )

  expect_equal(
    diagnostics$summary$tail_cutoff,
    0.20
  )
})


test_that("a sufficiently isolated observation is identified in the chi-square tail", {
  index <- seq_len(99)

  regular_returns <- cbind(
    0.01 * sin(index),
    0.01 * cos(index)
  )

  returns <- rbind(
    regular_returns,
    c(1, 1)
  )

  colnames(returns) <- c(
    "asset_a",
    "asset_b"
  )

  diagnostics <- make_multivariate_diagnostic(
    returns = returns,
    tail_cutoff = 0.01
  )

  expect_true(
    diagnostics$available
  )

  expect_true(
    diagnostics$summary$n_extreme >= 1L
  )

  expect_true(
    diagnostics$observations$tail_probability[[100]] <
      0.01
  )

  expect_equal(
    diagnostics$observations$mahalanobis_sq[[100]],
    max(
      diagnostics$observations$mahalanobis_sq
    )
  )
})


test_that("Mahalanobis diagnostics are translation invariant", {
  returns <- make_multivariate_returns()

  original <- make_multivariate_diagnostic(
    returns
  )

  shifted_returns <- sweep(
    returns,
    MARGIN = 2L,
    STATS = c(100, -50),
    FUN = "+"
  )

  shifted <- make_multivariate_diagnostic(
    shifted_returns
  )

  expect_equal(
    shifted$observations$mahalanobis_sq,
    original$observations$mahalanobis_sq
  )

  expect_equal(
    shifted$observations$tail_probability,
    original$observations$tail_probability
  )

  expect_equal(
    shifted$summary$qq_correlation,
    original$summary$qq_correlation
  )
})


test_that("Mahalanobis diagnostics are invariant to nonsingular rescaling", {
  returns <- make_multivariate_returns()

  original <- make_multivariate_diagnostic(
    returns
  )

  rescaled_returns <- sweep(
    returns,
    MARGIN = 2L,
    STATS = c(10, 0.25),
    FUN = "*"
  )

  rescaled <- make_multivariate_diagnostic(
    rescaled_returns
  )

  expect_equal(
    rescaled$observations$mahalanobis_sq,
    original$observations$mahalanobis_sq,
    tolerance = 1e-12
  )

  expect_equal(
    rescaled$observations$tail_probability,
    original$observations$tail_probability,
    tolerance = 1e-12
  )

  expect_equal(
    rescaled$summary$qq_correlation,
    original$summary$qq_correlation,
    tolerance = 1e-12
  )
})


test_that("Mahalanobis diagnostics are invariant to asset permutation", {
  returns <- make_multivariate_returns()

  original <- make_multivariate_diagnostic(
    returns
  )

  permuted_returns <- returns[
    ,
    c(
      "asset_b",
      "asset_a"
    ),
    drop = FALSE
  ]

  permuted <- make_multivariate_diagnostic(
    permuted_returns
  )

  expect_equal(
    permuted$observations$mahalanobis_sq,
    original$observations$mahalanobis_sq
  )

  expect_equal(
    permuted$observations$tail_probability,
    original$observations$tail_probability
  )

  expect_equal(
    permuted$summary$qq_correlation,
    original$summary$qq_correlation
  )
})


test_that("singular sample covariance makes the diagnostic unavailable", {
  returns <- matrix(
    c(
      1, 2,
      2, 4,
      3, 6,
      4, 8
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

  sample <- compute_sample_statistics(
    returns
  )

  diagnostics <- compute_multivariate_distribution(
    returns = returns,
    sample = sample
  )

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

  expect_true(
    is.na(
      diagnostics$summary$qq_correlation
    )
  )

  expect_true(
    is.na(
      diagnostics$summary$n_extreme
    )
  )
})


test_that("limited observations can make the diagnostic unavailable", {
  returns <- matrix(
    c(
      0.01, 0.02, 0.03,
      0.03, 0.01, 0.04
    ),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(
      NULL,
      c(
        "asset_a",
        "asset_b",
        "asset_c"
      )
    )
  )

  sample <- compute_sample_statistics(
    returns
  )

  diagnostics <- compute_multivariate_distribution(
    returns = returns,
    sample = sample
  )

  expect_false(
    diagnostics$available
  )

  expect_identical(
    diagnostics$reason,
    "sample_covariance_not_positive_definite"
  )
})


test_that("tail cutoff must be strictly between zero and one", {
  returns <- make_multivariate_returns()

  sample <- compute_sample_statistics(
    returns
  )

  invalid_cutoffs <- list(
    -0.1,
    0,
    1,
    1.1,
    NA_real_,
    Inf,
    c(0.01, 0.05),
    "0.01"
  )

  for (tail_cutoff in invalid_cutoffs) {
    expect_error(
      compute_multivariate_distribution(
        returns = returns,
        sample = sample,
        tail_cutoff = tail_cutoff
      ),
      "strictly between 0 and 1"
    )
  }
})


test_that("sample and returns must contain the same observations", {
  returns <- make_multivariate_returns()

  sample <- compute_sample_statistics(
    returns
  )

  invalid_sample <- sample
  invalid_sample$n_obs <- 5L

  expect_error(
    compute_multivariate_distribution(
      returns = returns,
      sample = invalid_sample
    ),
    "different numbers of observations"
  )
})


test_that("sample and returns must contain the same number of assets", {
  returns <- make_multivariate_returns()

  sample <- compute_sample_statistics(
    returns
  )

  invalid_sample <- sample
  invalid_sample$n_assets <- 3L

  expect_error(
    compute_multivariate_distribution(
      returns = returns,
      sample = invalid_sample
    ),
    "different numbers of assets"
  )
})


test_that("sample and return asset names must agree", {
  returns <- make_multivariate_returns()

  sample <- compute_sample_statistics(
    returns
  )

  names(sample$mean) <- c(
    "asset_b",
    "asset_a"
  )

  expect_error(
    compute_multivariate_distribution(
      returns = returns,
      sample = sample
    ),
    "same names in the same order"
  )
})
