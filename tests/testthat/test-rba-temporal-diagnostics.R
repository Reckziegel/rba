make_temporal_returns <- function() {
  matrix(
    c(
      0,  1,
      1,  0,
      2, -1,
      1,  0,
      0,  1,
      -1,  0,
      -2, -1,
      -1,  0,
      0,  1,
      1,  0,
      2, -1,
      1,  0
    ),
    nrow = 12,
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


test_that("temporal diagnostics return one row per asset", {
  returns <- make_temporal_returns()

  diagnostics <- compute_temporal_dependence(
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
      12L,
      12L
    )
  )
})


test_that("temporal diagnostics contain expected columns", {
  diagnostics <- compute_temporal_dependence(
    make_temporal_returns()
  )

  expect_identical(
    names(diagnostics),
    c(
      "asset",
      "n_obs",
      "max_lag",
      "returns_available",
      "returns_reason",
      "lag1_autocorrelation",
      "max_abs_autocorrelation",
      "max_abs_autocorrelation_lag",
      "ljung_box_statistic",
      "ljung_box_p_value",
      "squared_available",
      "squared_reason",
      "squared_lag1_autocorrelation",
      "squared_max_abs_autocorrelation",
      "squared_max_abs_autocorrelation_lag",
      "squared_ljung_box_statistic",
      "squared_ljung_box_p_value"
    )
  )
})


test_that("default temporal maximum lag is capped at ten", {
  returns <- matrix(
    rnorm(100),
    nrow = 50,
    ncol = 2
  )

  diagnostics <- compute_temporal_dependence(
    returns
  )

  expect_identical(
    diagnostics$max_lag,
    c(
      10L,
      10L
    )
  )
})


test_that("default temporal maximum lag respects short samples", {
  returns <- matrix(
    c(
      1, 4,
      2, 3,
      3, 2,
      4, 1
    ),
    nrow = 4,
    byrow = TRUE
  )

  diagnostics <- compute_temporal_dependence(
    returns
  )

  expect_identical(
    diagnostics$max_lag,
    c(
      3L,
      3L
    )
  )
})


test_that("explicit maximum lag is respected", {
  diagnostics <- compute_temporal_dependence(
    returns = make_temporal_returns(),
    max_lag = 4
  )

  expect_identical(
    diagnostics$max_lag,
    c(
      4L,
      4L
    )
  )
})


test_that("lag-one autocorrelation reproduces stats acf", {
  returns <- make_temporal_returns()

  diagnostics <- compute_temporal_dependence(
    returns = returns,
    max_lag = 4
  )

  expected <- stats::acf(
    returns[, "asset_a"],
    lag.max = 4,
    plot = FALSE,
    demean = TRUE
  )$acf

  expect_equal(
    diagnostics$lag1_autocorrelation[[1]],
    as.numeric(expected[2])
  )
})


test_that("maximum absolute autocorrelation is computed correctly", {
  returns <- make_temporal_returns()

  diagnostics <- compute_temporal_dependence(
    returns = returns,
    max_lag = 4
  )

  expected <- stats::acf(
    returns[, "asset_a"],
    lag.max = 4,
    plot = FALSE,
    demean = TRUE
  )$acf

  expected <- as.numeric(
    expected[-1]
  )

  expected_lag <- which.max(
    abs(expected)
  )

  expect_equal(
    diagnostics$max_abs_autocorrelation[[1]],
    abs(expected[[expected_lag]])
  )

  expect_identical(
    diagnostics$max_abs_autocorrelation_lag[[1]],
    as.integer(expected_lag)
  )
})


test_that("Ljung-Box statistics reproduce base R", {
  returns <- make_temporal_returns()

  diagnostics <- compute_temporal_dependence(
    returns = returns,
    max_lag = 4
  )

  expected <- stats::Box.test(
    returns[, "asset_a"],
    lag = 4,
    type = "Ljung-Box",
    fitdf = 0
  )

  expect_equal(
    diagnostics$ljung_box_statistic[[1]],
    unname(expected$statistic)
  )

  expect_equal(
    diagnostics$ljung_box_p_value[[1]],
    expected$p.value
  )
})


test_that("squared-return diagnostics use centered squared returns", {
  returns <- make_temporal_returns()

  diagnostics <- compute_temporal_dependence(
    returns = returns,
    max_lag = 4
  )

  x <- returns[, "asset_a"]

  squared_returns <- (
    x - mean(x)
  )^2

  expected_acf <- stats::acf(
    squared_returns,
    lag.max = 4,
    plot = FALSE,
    demean = TRUE
  )$acf

  expected_box <- stats::Box.test(
    squared_returns,
    lag = 4,
    type = "Ljung-Box",
    fitdf = 0
  )

  expect_equal(
    diagnostics$squared_lag1_autocorrelation[[1]],
    as.numeric(expected_acf[2])
  )

  expect_equal(
    diagnostics$squared_ljung_box_statistic[[1]],
    unname(expected_box$statistic)
  )

  expect_equal(
    diagnostics$squared_ljung_box_p_value[[1]],
    expected_box$p.value
  )
})


test_that("autocorrelation diagnostics are translation invariant", {
  returns <- make_temporal_returns()

  original <- compute_temporal_dependence(
    returns = returns,
    max_lag = 4
  )

  shifted_returns <- sweep(
    returns,
    MARGIN = 2L,
    STATS = c(
      100,
      -50
    ),
    FUN = "+"
  )

  shifted <- compute_temporal_dependence(
    returns = shifted_returns,
    max_lag = 4
  )

  expect_equal(
    shifted$lag1_autocorrelation,
    original$lag1_autocorrelation
  )

  expect_equal(
    shifted$max_abs_autocorrelation,
    original$max_abs_autocorrelation
  )

  expect_equal(
    shifted$ljung_box_statistic,
    original$ljung_box_statistic
  )

  expect_equal(
    shifted$squared_lag1_autocorrelation,
    original$squared_lag1_autocorrelation
  )

  expect_equal(
    shifted$squared_max_abs_autocorrelation,
    original$squared_max_abs_autocorrelation
  )
})


test_that("autocorrelation diagnostics are invariant to nonzero rescaling", {
  returns <- make_temporal_returns()

  original <- compute_temporal_dependence(
    returns = returns,
    max_lag = 4
  )

  scaled_returns <- sweep(
    returns,
    MARGIN = 2L,
    STATS = c(
      10,
      -0.25
    ),
    FUN = "*"
  )

  scaled <- compute_temporal_dependence(
    returns = scaled_returns,
    max_lag = 4
  )

  expect_equal(
    scaled$lag1_autocorrelation,
    original$lag1_autocorrelation
  )

  expect_equal(
    scaled$max_abs_autocorrelation,
    original$max_abs_autocorrelation
  )

  expect_equal(
    scaled$ljung_box_p_value,
    original$ljung_box_p_value
  )

  expect_equal(
    scaled$squared_lag1_autocorrelation,
    original$squared_lag1_autocorrelation
  )

  expect_equal(
    scaled$squared_max_abs_autocorrelation,
    original$squared_max_abs_autocorrelation
  )

  expect_equal(
    scaled$squared_ljung_box_p_value,
    original$squared_ljung_box_p_value
  )
})


test_that("strong serial dependence is detected descriptively", {
  returns <- matrix(
    seq_len(100),
    ncol = 1,
    dimnames = list(
      NULL,
      "asset_a"
    )
  )

  diagnostics <- compute_temporal_dependence(
    returns = returns,
    max_lag = 10
  )

  expect_true(
    diagnostics$lag1_autocorrelation > 0.9
  )

  expect_true(
    diagnostics$max_abs_autocorrelation > 0.9
  )

  expect_true(
    diagnostics$ljung_box_p_value < 0.01
  )
})


test_that("squared returns can reveal second-order dependence", {
  signs <- rep(
    c(
      -1,
      1,
      1,
      -1,
      1,
      -1
    ),
    length.out = 120
  )

  volatility <- rep(
    c(
      rep(1, 20),
      rep(5, 20)
    ),
    length.out = 120
  )

  returns <- matrix(
    signs * volatility,
    ncol = 1,
    dimnames = list(
      NULL,
      "asset_a"
    )
  )

  diagnostics <- compute_temporal_dependence(
    returns = returns,
    max_lag = 10
  )

  expect_true(
    diagnostics$squared_available
  )

  expect_true(
    diagnostics$squared_max_abs_autocorrelation >
      0.5
  )

  expect_true(
    diagnostics$squared_ljung_box_p_value <
      0.01
  )
})


test_that("constant series have unavailable temporal diagnostics", {
  returns <- matrix(
    rep(
      0.01,
      20
    ),
    ncol = 1,
    dimnames = list(
      NULL,
      "asset_a"
    )
  )

  diagnostics <- compute_temporal_dependence(
    returns
  )

  expect_false(
    diagnostics$returns_available
  )

  expect_identical(
    diagnostics$returns_reason,
    "zero_variance"
  )

  expect_true(
    is.na(
      diagnostics$lag1_autocorrelation
    )
  )

  expect_false(
    diagnostics$squared_available
  )

  expect_identical(
    diagnostics$squared_reason,
    "zero_variance"
  )
})


test_that("squared diagnostics can be unavailable while return diagnostics exist", {
  returns <- matrix(
    rep(
      c(
        -1,
        1
      ),
      10
    ),
    ncol = 1,
    dimnames = list(
      NULL,
      "asset_a"
    )
  )

  diagnostics <- compute_temporal_dependence(
    returns = returns,
    max_lag = 4
  )

  expect_true(
    diagnostics$returns_available
  )

  expect_false(
    diagnostics$squared_available
  )

  expect_identical(
    diagnostics$squared_reason,
    "zero_variance"
  )
})


test_that("a single observation makes temporal diagnostics unavailable", {
  returns <- matrix(
    c(
      0.01,
      0.02
    ),
    nrow = 1,
    dimnames = list(
      NULL,
      c(
        "asset_a",
        "asset_b"
      )
    )
  )

  diagnostics <- compute_temporal_dependence(
    returns
  )

  expect_true(
    all(
      !diagnostics$returns_available
    )
  )

  expect_true(
    all(
      diagnostics$returns_reason ==
        "insufficient_observations"
    )
  )

  expect_true(
    all(
      is.na(
        diagnostics$max_lag
      )
    )
  )
})


test_that("unnamed assets receive deterministic labels", {
  returns <- unname(
    make_temporal_returns()
  )

  diagnostics <- compute_temporal_dependence(
    returns
  )

  expect_identical(
    diagnostics$asset,
    c(
      "asset_1",
      "asset_2"
    )
  )
})


test_that("temporal diagnostics are invariant to asset permutation", {
  returns <- make_temporal_returns()

  original <- compute_temporal_dependence(
    returns = returns,
    max_lag = 4
  )

  permutation <- c(
    "asset_b",
    "asset_a"
  )

  permuted <- compute_temporal_dependence(
    returns = returns[
      ,
      permutation,
      drop = FALSE
    ],
    max_lag = 4
  )

  expected <- original[
    match(
      permutation,
      original$asset
    ),
  ]

  expect_equal(
    permuted$lag1_autocorrelation,
    expected$lag1_autocorrelation
  )

  expect_equal(
    permuted$max_abs_autocorrelation,
    expected$max_abs_autocorrelation
  )

  expect_equal(
    permuted$ljung_box_p_value,
    expected$ljung_box_p_value
  )

  expect_equal(
    permuted$squared_lag1_autocorrelation,
    expected$squared_lag1_autocorrelation
  )

  expect_equal(
    permuted$squared_ljung_box_p_value,
    expected$squared_ljung_box_p_value
  )
})


test_that("maximum lag must be a positive integer", {
  returns <- make_temporal_returns()

  invalid_lags <- list(
    0,
    -1,
    1.5,
    NA_real_,
    Inf,
    c(
      1,
      2
    ),
    "4"
  )

  for (max_lag in invalid_lags) {
    expect_error(
      compute_temporal_dependence(
        returns = returns,
        max_lag = max_lag
      ),
      "positive integer"
    )
  }
})


test_that("maximum lag must be smaller than sample size", {
  returns <- make_temporal_returns()

  expect_error(
    compute_temporal_dependence(
      returns = returns,
      max_lag = nrow(returns)
    ),
    "smaller than the number of observations"
  )

  expect_error(
    compute_temporal_dependence(
      returns = returns,
      max_lag = nrow(returns) + 1L
    ),
    "smaller than the number of observations"
  )
})
