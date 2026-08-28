make_returns <- function() {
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
      c("asset_a", "asset_b")
    )
  )
}


test_that("compute_sample_statistics() returns the expected structure", {
  returns <- make_returns()

  result <- compute_sample_statistics(returns)

  expect_identical(
    names(result),
    c(
      "n_obs",
      "n_assets",
      "mean",
      "covariance",
      "asset_names"
    )
  )

  expect_identical(result$n_obs, 4L)
  expect_identical(result$n_assets, 2L)

  expect_identical(
    result$asset_names,
    c("asset_a", "asset_b")
  )
})


test_that("sample mean matches column means", {
  returns <- make_returns()

  result <- compute_sample_statistics(returns)

  expected <- colMeans(returns)

  expect_equal(
    result$mean,
    expected
  )
})


test_that("sample covariance uses divisor n_obs", {
  returns <- make_returns()

  result <- compute_sample_statistics(returns)

  n_obs <- nrow(returns)

  expected <- stats::cov(returns) *
    (n_obs - 1) / n_obs

  expect_equal(
    result$covariance,
    expected
  )
})


test_that("sample covariance reproduces the centered cross-product identity", {
  returns <- make_returns()

  result <- compute_sample_statistics(returns)

  centered_returns <- sweep(
    returns,
    MARGIN = 2L,
    STATS = colMeans(returns),
    FUN = "-"
  )

  expected_scatter <- crossprod(centered_returns)

  expect_equal(
    result$n_obs * result$covariance,
    expected_scatter
  )
})


test_that("sample covariance differs from the usual unbiased covariance", {
  returns <- make_returns()

  result <- compute_sample_statistics(returns)

  unbiased_covariance <- stats::cov(returns)

  expect_false(
    isTRUE(
      all.equal(
        result$covariance,
        unbiased_covariance
      )
    )
  )

  expect_equal(
    result$covariance,
    unbiased_covariance *
      (nrow(returns) - 1) / nrow(returns)
  )
})


test_that("asset names are preserved in sample statistics", {
  returns <- make_returns()

  result <- compute_sample_statistics(returns)

  expect_identical(
    names(result$mean),
    colnames(returns)
  )

  expect_identical(
    rownames(result$covariance),
    colnames(returns)
  )

  expect_identical(
    colnames(result$covariance),
    colnames(returns)
  )
})


test_that("unnamed return matrices remain unnamed", {
  returns <- unname(make_returns())

  result <- compute_sample_statistics(returns)

  expect_null(result$asset_names)
  expect_null(names(result$mean))
  expect_null(dimnames(result$covariance))
})


test_that("numeric data frames are accepted", {
  returns <- make_returns()

  returns_df <- data.frame(
    asset_a = returns[, "asset_a"],
    asset_b = returns[, "asset_b"]
  )

  matrix_result <- compute_sample_statistics(returns)
  data_frame_result <- compute_sample_statistics(returns_df)

  expect_equal(
    data_frame_result$mean,
    matrix_result$mean
  )

  expect_equal(
    data_frame_result$covariance,
    matrix_result$covariance
  )
})


test_that("non-numeric columns are rejected", {
  returns <- data.frame(
    asset_a = c(0.01, 0.02, 0.03),
    asset_b = c("a", "b", "c")
  )

  expect_error(
    compute_sample_statistics(returns),
    "All columns"
  )

  expect_error(
    compute_sample_statistics(returns),
    "asset_b"
  )
})


test_that("non-matrix and non-data-frame inputs are rejected", {
  expect_error(
    compute_sample_statistics(
      c(0.01, 0.02, 0.03)
    ),
    "numeric matrix or data frame"
  )
})


test_that("non-numeric matrices are rejected", {
  returns <- matrix(
    c("a", "b", "c", "d"),
    nrow = 2
  )

  expect_error(
    compute_sample_statistics(returns),
    "must be numeric"
  )
})


test_that("empty return matrices are rejected", {
  no_observations <- matrix(
    numeric(),
    nrow = 0,
    ncol = 2
  )

  no_assets <- matrix(
    numeric(),
    nrow = 2,
    ncol = 0
  )

  expect_error(
    compute_sample_statistics(no_observations),
    "at least one observation"
  )

  expect_error(
    compute_sample_statistics(no_assets),
    "at least one asset"
  )
})


test_that("non-finite return values are rejected", {
  returns_na <- make_returns()
  returns_na[1, 1] <- NA_real_

  returns_inf <- make_returns()
  returns_inf[1, 1] <- Inf

  expect_error(
    compute_sample_statistics(returns_na),
    "finite values"
  )

  expect_error(
    compute_sample_statistics(returns_inf),
    "finite values"
  )
})


test_that("invalid asset names are rejected", {
  returns <- make_returns()

  duplicated <- returns
  colnames(duplicated) <- c("asset_a", "asset_a")

  missing <- returns
  colnames(missing) <- c("asset_a", "")

  expect_error(
    compute_sample_statistics(duplicated),
    "unique"
  )

  expect_error(
    compute_sample_statistics(missing),
    "non-empty"
  )
})


test_that("one observation is mathematically valid", {
  returns <- matrix(
    c(0.01, 0.02),
    nrow = 1,
    dimnames = list(
      NULL,
      c("asset_a", "asset_b")
    )
  )

  result <- compute_sample_statistics(returns)

  expect_identical(result$n_obs, 1L)

  expect_equal(
    result$mean,
    c(
      asset_a = 0.01,
      asset_b = 0.02
    )
  )

  expect_equal(
    result$covariance,
    matrix(
      0,
      nrow = 2,
      ncol = 2,
      dimnames = list(
        c("asset_a", "asset_b"),
        c("asset_a", "asset_b")
      )
    )
  )
})


test_that("singular sample covariance is allowed", {
  returns <- matrix(
    c(
      0.01, 0.02, 0.03,
      0.02, 0.04, 0.06
    ),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(
      NULL,
      c("asset_a", "asset_b", "asset_c")
    )
  )

  result <- compute_sample_statistics(returns)

  expect_identical(result$n_assets, 3L)
  expect_identical(result$n_obs, 2L)

  expect_true(
    qr(result$covariance)$rank < result$n_assets
  )
})


test_that("permuting assets only permutes sample statistics", {
  returns <- make_returns()

  result <- compute_sample_statistics(returns)

  permutation <- c("asset_b", "asset_a")

  permuted_result <- compute_sample_statistics(
    returns[, permutation, drop = FALSE]
  )

  expect_equal(
    permuted_result$mean,
    result$mean[permutation]
  )

  expect_equal(
    permuted_result$covariance,
    result$covariance[
      permutation,
      permutation,
      drop = FALSE
    ]
  )
})


test_that("renaming assets does not change numerical statistics", {
  returns <- make_returns()

  renamed_returns <- returns
  colnames(renamed_returns) <- c("x", "y")

  original <- compute_sample_statistics(returns)
  renamed <- compute_sample_statistics(renamed_returns)

  expect_equal(
    unname(renamed$mean),
    unname(original$mean)
  )

  expect_equal(
    unname(renamed$covariance),
    unname(original$covariance)
  )
})


test_that("adding a constant shifts mean but not covariance", {
  returns <- make_returns()

  shifts <- c(
    asset_a = 0.10,
    asset_b = -0.05
  )

  shifted_returns <- sweep(
    returns,
    MARGIN = 2L,
    STATS = shifts,
    FUN = "+"
  )

  original <- compute_sample_statistics(returns)
  shifted <- compute_sample_statistics(shifted_returns)

  expect_equal(
    shifted$mean,
    original$mean + shifts
  )

  expect_equal(
    shifted$covariance,
    original$covariance
  )
})
