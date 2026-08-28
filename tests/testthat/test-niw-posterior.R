make_niw_prior <- function(
    mean_weight = 0.5,
    covariance_weight = 0.5
) {
  covariance <- matrix(
    c(
      0.04, 0.01,
      0.01, 0.09
    ),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(
      c("asset_a", "asset_b"),
      c("asset_a", "asset_b")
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

make_named_diag <- function(x, asset_names) {
  covariance <- diag(x)

  dimnames(covariance) <- list(
    asset_names,
    asset_names
  )

  covariance
}


test_that("resolve_niw_prior() converts weights into strengths", {
  prior <- make_niw_prior(
    mean_weight = 0.8,
    covariance_weight = 0.6
  )

  resolved <- resolve_niw_prior(
    prior = prior,
    n_obs = 100
  )

  expect_equal(
    resolved$mean_strength,
    400
  )

  expect_equal(
    resolved$covariance_strength,
    150
  )
})


test_that("prior weights represent fixed relative information", {
  prior <- make_niw_prior(
    mean_weight = 0.8,
    covariance_weight = 0.6
  )

  resolved_100 <- resolve_niw_prior(
    prior = prior,
    n_obs = 100
  )

  resolved_200 <- resolve_niw_prior(
    prior = prior,
    n_obs = 200
  )

  expect_equal(
    resolved_200$mean_strength,
    2 * resolved_100$mean_strength
  )

  expect_equal(
    resolved_200$covariance_strength,
    2 * resolved_100$covariance_strength
  )

  expect_equal(
    resolved_100$mean_strength /
      (resolved_100$mean_strength + 100),
    0.8
  )

  expect_equal(
    resolved_200$mean_strength /
      (resolved_200$mean_strength + 200),
    0.8
  )
})


test_that("resolve_niw_prior() requires an rba_prior", {
  expect_error(
    resolve_niw_prior(
      prior = list(),
      n_obs = 100
    ),
    "rba_prior"
  )
})


test_that("n_obs must be a positive integer", {
  prior <- make_niw_prior()

  invalid_n_obs <- list(
    0,
    -1,
    1.5,
    Inf,
    NA_real_,
    c(10, 20)
  )

  for (n_obs in invalid_n_obs) {
    expect_error(
      resolve_niw_prior(
        prior = prior,
        n_obs = n_obs
      ),
      "positive integer"
    )
  }
})


test_that("covariance strength must define a valid Wishart prior", {
  asset_names <- paste0("asset_", seq_len(5))

  prior <- rba_prior(
    mean = stats::setNames(
      rep(0, 5),
      asset_names
    ),
    covariance = make_named_diag(
      x = 5,
      asset_names = asset_names
    ),
    mean_weight = 0.5,
    covariance_weight = 0.5
  )

  expect_error(
    resolve_niw_prior(
      prior = prior,
      n_obs = 2
    ),
    "too small"
  )

  expect_error(
    resolve_niw_prior(
      prior = prior,
      n_obs = 2
    ),
    "66.67"
  )
})


test_that("Wishart lower bound is strict", {
  asset_names <- paste0("asset_", seq_len(3))

  covariance <- make_named_diag(
    x = 3,
    asset_names = asset_names
  )

  prior_boundary <- rba_prior(
    mean = stats::setNames(
      rep(0, 3),
      asset_names
    ),
    covariance = covariance,
    mean_weight = 0.5,
    covariance_weight = 1 / 3
  )

  expect_error(
    resolve_niw_prior(
      prior = prior_boundary,
      n_obs = 4
    ),
    "too small"
  )

  prior_valid <- rba_prior(
    mean = stats::setNames(
      rep(0, 3),
      asset_names
    ),
    covariance = covariance,
    mean_weight = 0.5,
    covariance_weight = 0.34
  )

  expect_no_error(
    resolve_niw_prior(
      prior = prior_valid,
      n_obs = 4
    )
  )
})


test_that("compute_niw_posterior() reproduces a known case", {
  prior <- make_niw_prior(
    mean_weight = 0.5,
    covariance_weight = 0.5
  )

  sample_mean <- c(
    asset_a = 0.01,
    asset_b = 0.03
  )

  sample_covariance <- matrix(
    c(
      0.02, 0.005,
      0.005, 0.03
    ),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(
      c("asset_a", "asset_b"),
      c("asset_a", "asset_b")
    )
  )

  posterior <- compute_niw_posterior(
    sample_mean = sample_mean,
    sample_covariance = sample_covariance,
    n_obs = 4,
    prior = prior
  )

  expected_mean <- c(
    asset_a = 0.015,
    asset_b = 0.020
  )

  expected_covariance <- matrix(
    c(
      0.030025, 0.007450,
      0.007450, 0.060100
    ),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(
      c("asset_a", "asset_b"),
      c("asset_a", "asset_b")
    )
  )

  expect_equal(
    posterior$mean_strength,
    8
  )

  expect_equal(
    posterior$covariance_strength,
    8
  )

  expect_equal(
    posterior$mean,
    expected_mean
  )

  expect_equal(
    posterior$covariance,
    expected_covariance
  )
})


test_that("posterior mean uses the requested prior weight exactly", {
  prior <- make_niw_prior(
    mean_weight = 0.8,
    covariance_weight = 0.5
  )

  sample_mean <- c(
    asset_a = 0.01,
    asset_b = 0.03
  )

  sample_covariance <- make_named_diag(
    x = c(0.02, 0.03),
    asset_names = c("asset_a", "asset_b")
  )

  posterior <- compute_niw_posterior(
    sample_mean = sample_mean,
    sample_covariance = sample_covariance,
    n_obs = 100,
    prior = prior
  )

  expected <- 0.8 * prior$mean +
    0.2 * sample_mean

  expect_equal(
    posterior$mean,
    expected
  )
})


test_that("covariance update is exact when means agree", {
  prior <- make_niw_prior(
    mean_weight = 0.8,
    covariance_weight = 0.7
  )

  sample_mean <- prior$mean

  sample_covariance <- matrix(
    c(
      0.02, 0.005,
      0.005, 0.03
    ),
    nrow = 2,
    byrow = TRUE,
    dimnames = dimnames(prior$covariance)
  )

  posterior <- compute_niw_posterior(
    sample_mean = sample_mean,
    sample_covariance = sample_covariance,
    n_obs = 100,
    prior = prior
  )

  expected <- 0.7 * prior$covariance +
    0.3 * sample_covariance

  expect_equal(
    posterior$covariance,
    expected
  )
})


test_that("mean disagreement contributes to posterior covariance", {
  prior <- make_niw_prior(
    mean_weight = 0.5,
    covariance_weight = 0.5
  )

  sample_mean <- c(
    asset_a = 0.01,
    asset_b = 0.03
  )

  sample_covariance <- matrix(
    c(
      0.02, 0.005,
      0.005, 0.03
    ),
    nrow = 2,
    byrow = TRUE,
    dimnames = dimnames(prior$covariance)
  )

  posterior <- compute_niw_posterior(
    sample_mean = sample_mean,
    sample_covariance = sample_covariance,
    n_obs = 4,
    prior = prior
  )

  baseline <- 0.5 * prior$covariance +
    0.5 * sample_covariance

  difference <- posterior$covariance - baseline

  expected_difference <- matrix(
    c(
      0.000025, -0.000050,
      -0.000050, 0.000100
    ),
    nrow = 2,
    byrow = TRUE,
    dimnames = dimnames(prior$covariance)
  )

  expect_equal(
    difference,
    expected_difference
  )

  expect_true(
    min(eigen(
      difference,
      symmetric = TRUE,
      only.values = TRUE
    )$values) > -1e-12
  )
})


test_that("singular sample covariance can produce valid posterior covariance", {
  prior <- make_niw_prior(
    mean_weight = 0.5,
    covariance_weight = 0.5
  )

  sample_mean <- c(
    asset_a = 0.01,
    asset_b = 0.02
  )

  sample_covariance <- matrix(
    c(
      1, 1,
      1, 1
    ),
    nrow = 2,
    dimnames = dimnames(prior$covariance)
  )

  expect_equal(
    qr(sample_covariance)$rank,
    1L
  )

  posterior <- compute_niw_posterior(
    sample_mean = sample_mean,
    sample_covariance = sample_covariance,
    n_obs = 4,
    prior = prior
  )

  expect_no_error(
    chol(posterior$covariance)
  )
})


test_that("posterior preserves asset names", {
  prior <- make_niw_prior()

  sample_mean <- c(
    asset_a = 0.01,
    asset_b = 0.03
  )

  sample_covariance <- make_named_diag(
    x = 2,
    asset_names = c("asset_a", "asset_b")
  )

  posterior <- compute_niw_posterior(
    sample_mean = sample_mean,
    sample_covariance = sample_covariance,
    n_obs = 10,
    prior = prior
  )

  expect_identical(
    names(posterior$mean),
    c("asset_a", "asset_b")
  )

  expect_identical(
    rownames(posterior$covariance),
    c("asset_a", "asset_b")
  )

  expect_identical(
    colnames(posterior$covariance),
    c("asset_a", "asset_b")
  )
})


test_that("incompatible sample dimensions are rejected", {
  prior <- make_niw_prior()

  expect_error(
    compute_niw_posterior(
      sample_mean = c(0.01, 0.02, 0.03),
      sample_covariance = diag(3),
      n_obs = 10,
      prior = prior
    ),
    "incompatible length"
  )

  expect_error(
    compute_niw_posterior(
      sample_mean = c(0.01, 0.02),
      sample_covariance = diag(3),
      n_obs = 10,
      prior = prior
    ),
    "2 x 2"
  )
})


test_that("inconsistent sample and prior asset names are rejected", {
  prior <- make_niw_prior()

  sample_mean <- c(
    asset_b = 0.01,
    asset_a = 0.02
  )

  sample_covariance <- make_named_diag(
    x = 2,
    asset_names = c("asset_a", "asset_b")
  )

  expect_error(
    compute_niw_posterior(
      sample_mean = sample_mean,
      sample_covariance = sample_covariance,
      n_obs = 10,
      prior = prior
    ),
    "same names in the same order"
  )
})


test_that("permuting assets only permutes posterior parameters", {
  prior <- make_niw_prior()

  sample_mean <- c(
    asset_a = 0.01,
    asset_b = 0.03
  )

  sample_covariance <- matrix(
    c(
      0.02, 0.005,
      0.005, 0.03
    ),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(
      c("asset_a", "asset_b"),
      c("asset_a", "asset_b")
    )
  )

  posterior <- compute_niw_posterior(
    sample_mean = sample_mean,
    sample_covariance = sample_covariance,
    n_obs = 10,
    prior = prior
  )

  permutation <- c("asset_b", "asset_a")

  permuted_prior <- rba_prior(
    mean = prior$mean[permutation],
    covariance = prior$covariance[
      permutation,
      permutation,
      drop = FALSE
    ],
    mean_weight = prior$mean_weight,
    covariance_weight = prior$covariance_weight
  )

  permuted_posterior <- compute_niw_posterior(
    sample_mean = sample_mean[permutation],
    sample_covariance = sample_covariance[
      permutation,
      permutation,
      drop = FALSE
    ],
    n_obs = 10,
    prior = permuted_prior
  )

  expect_equal(
    permuted_posterior$mean,
    posterior$mean[permutation]
  )

  expect_equal(
    permuted_posterior$covariance,
    posterior$covariance[
      permutation,
      permutation,
      drop = FALSE
    ]
  )
})
