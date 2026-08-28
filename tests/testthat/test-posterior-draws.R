test_that("draw_bartlett_factor returns a valid lower-triangular factor", {
  set.seed(123)

  factor <- draw_bartlett_factor(
    n_assets = 4L,
    degrees_of_freedom = 7.5
  )

  expect_equal(
    dim(factor),
    c(4L, 4L)
  )

  expect_true(
    all(factor[upper.tri(factor)] == 0)
  )

  expect_true(
    all(diag(factor) > 0)
  )

  expect_true(
    all(is.finite(factor))
  )
})


test_that("draw_bartlett_factor supports non-integer degrees of freedom", {
  set.seed(123)

  factor <- draw_bartlett_factor(
    n_assets = 4L,
    degrees_of_freedom = 3.25
  )

  expect_equal(
    dim(factor),
    c(4L, 4L)
  )

  expect_true(
    all(diag(factor) > 0)
  )

  expect_true(
    all(is.finite(factor))
  )
})


test_that("draw_bartlett_factor works immediately above Wishart boundary", {
  set.seed(123)

  factor <- draw_bartlett_factor(
    n_assets = 3L,
    degrees_of_freedom = 2.01
  )

  expect_equal(
    dim(factor),
    c(3L, 3L)
  )

  expect_true(
    all(diag(factor) > 0)
  )
})


test_that("draw_bartlett_factor validates number of assets", {
  expect_error(
    draw_bartlett_factor(
      n_assets = 0L,
      degrees_of_freedom = 5
    ),
    "positive whole number"
  )

  expect_error(
    draw_bartlett_factor(
      n_assets = 2.5,
      degrees_of_freedom = 5
    ),
    "positive whole number"
  )
})


test_that("draw_bartlett_factor enforces Wishart existence condition", {
  expect_error(
    draw_bartlett_factor(
      n_assets = 3L,
      degrees_of_freedom = 2
    ),
    "must be greater than"
  )

  expect_silent(
    draw_bartlett_factor(
      n_assets = 3L,
      degrees_of_freedom = 2.1
    )
  )
})


test_that("draw_inverse_wishart_factor returns a covariance factor", {
  reference_covariance <- matrix(
    c(
      1.50, 0.30,
      0.30, 0.80
    ),
    nrow = 2L,
    byrow = TRUE
  )

  reference_cholesky <- t(
    chol(reference_covariance)
  )

  set.seed(123)

  factor <- draw_inverse_wishart_factor(
    reference_cholesky = reference_cholesky,
    degrees_of_freedom = 5.5
  )

  covariance <- tcrossprod(factor)

  expect_equal(
    dim(factor),
    c(2L, 2L)
  )

  expect_equal(
    covariance,
    t(covariance),
    tolerance = 1e-14
  )

  expect_silent(
    chol(covariance)
  )

  expect_true(
    all(is.finite(covariance))
  )
})


test_that("inverse-Wishart factor implements the Bartlett transformation", {
  reference_covariance <- matrix(
    c(
      1.50, 0.30,
      0.30, 0.80
    ),
    nrow = 2L,
    byrow = TRUE
  )

  reference_cholesky <- t(
    chol(reference_covariance)
  )

  degrees_of_freedom <- 5.5

  set.seed(123)

  bartlett_factor <- draw_bartlett_factor(
    n_assets = 2L,
    degrees_of_freedom = degrees_of_freedom
  )

  expected_factor <- sqrt(degrees_of_freedom) * t(
    forwardsolve(
      bartlett_factor,
      t(reference_cholesky)
    )
  )

  set.seed(123)

  factor <- draw_inverse_wishart_factor(
    reference_cholesky = reference_cholesky,
    degrees_of_freedom = degrees_of_freedom
  )

  expect_equal(
    factor,
    expected_factor,
    tolerance = 0
  )
})


test_that("inverse-Wishart factor produces the expected precision transform", {
  reference_covariance <- matrix(
    c(
      1.50, 0.30,
      0.30, 0.80
    ),
    nrow = 2L,
    byrow = TRUE
  )

  reference_cholesky <- t(
    chol(reference_covariance)
  )

  degrees_of_freedom <- 5.5

  set.seed(123)

  bartlett_factor <- draw_bartlett_factor(
    n_assets = 2L,
    degrees_of_freedom = degrees_of_freedom
  )

  transformed_bartlett <- backsolve(
    t(reference_cholesky),
    bartlett_factor
  )

  expected_precision <- tcrossprod(
    transformed_bartlett
  ) / degrees_of_freedom

  set.seed(123)

  factor <- draw_inverse_wishart_factor(
    reference_cholesky = reference_cholesky,
    degrees_of_freedom = degrees_of_freedom
  )

  covariance <- tcrossprod(factor)

  observed_precision <- chol2inv(
    chol(covariance)
  )

  expect_equal(
    observed_precision,
    expected_precision,
    tolerance = 1e-12
  )
})


test_that("draw_inverse_wishart_factor requires a lower Cholesky factor", {
  reference_covariance <- matrix(
    c(
      1.50, 0.30,
      0.30, 0.80
    ),
    nrow = 2L,
    byrow = TRUE
  )

  upper_cholesky <- chol(
    reference_covariance
  )

  expect_error(
    draw_inverse_wishart_factor(
      reference_cholesky = upper_cholesky,
      degrees_of_freedom = 5
    ),
    "lower-triangular"
  )
})

test_that("draw_niw_posterior returns one joint posterior draw", {
  asset_names <- c(
    "asset_a",
    "asset_b"
  )

  posterior_mean <- stats::setNames(
    c(0.05, 0.08),
    asset_names
  )

  reference_covariance <- matrix(
    c(
      1.50, 0.30,
      0.30, 0.80
    ),
    nrow = 2L,
    byrow = TRUE,
    dimnames = list(
      asset_names,
      asset_names
    )
  )

  reference_cholesky <- t(
    chol(reference_covariance)
  )

  set.seed(123)

  draw <- draw_niw_posterior(
    posterior_mean = posterior_mean,
    mean_strength = 20,
    reference_cholesky = reference_cholesky,
    covariance_strength = 5.5
  )

  expect_named(
    draw,
    c(
      "mean",
      "covariance"
    )
  )

  expect_length(
    draw$mean,
    2L
  )

  expect_equal(
    dim(draw$covariance),
    c(2L, 2L)
  )

  expect_true(
    all(is.finite(draw$mean))
  )

  expect_true(
    all(is.finite(draw$covariance))
  )
})


test_that("draw_niw_posterior preserves asset names and order", {
  asset_names <- c(
    "asset_b",
    "asset_a",
    "asset_c"
  )

  posterior_mean <- stats::setNames(
    c(0.02, 0.04, 0.06),
    asset_names
  )

  reference_covariance <- diag(
    c(1.0, 1.5, 2.0)
  )

  dimnames(reference_covariance) <- list(
    asset_names,
    asset_names
  )

  reference_cholesky <- t(
    chol(reference_covariance)
  )

  set.seed(123)

  draw <- draw_niw_posterior(
    posterior_mean = posterior_mean,
    mean_strength = 10,
    reference_cholesky = reference_cholesky,
    covariance_strength = 6.5
  )

  expect_identical(
    names(draw$mean),
    asset_names
  )

  expect_identical(
    rownames(draw$covariance),
    asset_names
  )

  expect_identical(
    colnames(draw$covariance),
    asset_names
  )
})


test_that("draw_niw_posterior covariance is symmetric positive definite", {
  posterior_mean <- c(
    0.05,
    0.08,
    0.03
  )

  reference_covariance <- matrix(
    c(
      1.50, 0.30, 0.10,
      0.30, 0.80, 0.20,
      0.10, 0.20, 1.20
    ),
    nrow = 3L,
    byrow = TRUE
  )

  reference_cholesky <- t(
    chol(reference_covariance)
  )

  set.seed(123)

  draw <- draw_niw_posterior(
    posterior_mean = posterior_mean,
    mean_strength = 15,
    reference_cholesky = reference_cholesky,
    covariance_strength = 5.5
  )

  expect_equal(
    draw$covariance,
    t(draw$covariance),
    tolerance = 1e-14
  )

  expect_silent(
    chol(draw$covariance)
  )
})


test_that("draw_niw_posterior reuses covariance factor for conditional mean", {
  posterior_mean <- c(
    0.05,
    0.08
  )

  reference_covariance <- matrix(
    c(
      1.50, 0.30,
      0.30, 0.80
    ),
    nrow = 2L,
    byrow = TRUE
  )

  reference_cholesky <- t(
    chol(reference_covariance)
  )

  mean_strength <- 20
  covariance_strength <- 5.5

  set.seed(123)

  covariance_factor <- draw_inverse_wishart_factor(
    reference_cholesky = reference_cholesky,
    degrees_of_freedom = covariance_strength
  )

  standard_normal_draw <- stats::rnorm(
    2L
  )

  expected_covariance <- tcrossprod(
    covariance_factor
  )

  expected_mean <- posterior_mean +
    drop(covariance_factor %*% standard_normal_draw) /
    sqrt(mean_strength)

  set.seed(123)

  draw <- draw_niw_posterior(
    posterior_mean = posterior_mean,
    mean_strength = mean_strength,
    reference_cholesky = reference_cholesky,
    covariance_strength = covariance_strength
  )

  expect_equal(
    draw$covariance,
    expected_covariance,
    tolerance = 0
  )

  expect_equal(
    draw$mean,
    expected_mean,
    tolerance = 0
  )
})


test_that("draw_niw_posterior supports posterior without covariance mean", {
  posterior_mean <- c(
    0.05,
    0.08,
    0.03
  )

  reference_covariance <- diag(
    3L
  )

  reference_cholesky <- t(
    chol(reference_covariance)
  )

  covariance_strength <- 2.5

  expect_true(
    covariance_strength > length(posterior_mean) - 1
  )

  expect_true(
    covariance_strength <= length(posterior_mean) + 1
  )

  set.seed(123)

  draw <- draw_niw_posterior(
    posterior_mean = posterior_mean,
    mean_strength = 10,
    reference_cholesky = reference_cholesky,
    covariance_strength = covariance_strength
  )

  expect_true(
    all(is.finite(draw$mean))
  )

  expect_silent(
    chol(draw$covariance)
  )
})


test_that("draw_niw_posterior validates posterior mean", {
  reference_cholesky <- diag(2L)

  expect_error(
    draw_niw_posterior(
      posterior_mean = c(0, NA_real_),
      mean_strength = 10,
      reference_cholesky = reference_cholesky,
      covariance_strength = 5
    ),
    "finite numeric vector"
  )
})


test_that("draw_niw_posterior validates mean strength", {
  posterior_mean <- c(0, 0)
  reference_cholesky <- diag(2L)

  expect_error(
    draw_niw_posterior(
      posterior_mean = posterior_mean,
      mean_strength = 0,
      reference_cholesky = reference_cholesky,
      covariance_strength = 5
    ),
    "strictly positive"
  )
})


test_that("draw_niw_posterior validates covariance dimensions", {
  posterior_mean <- c(0, 0, 0)
  reference_cholesky <- diag(2L)

  expect_error(
    draw_niw_posterior(
      posterior_mean = posterior_mean,
      mean_strength = 10,
      reference_cholesky = reference_cholesky,
      covariance_strength = 5
    ),
    "3.*3"
  )
})

make_posterior_draws_fit <- function() {
  asset_names <- c(
    "asset_a",
    "asset_b",
    "asset_c"
  )

  returns <- matrix(
    c(
      -0.02,  0.01,  0.03,
      0.01, -0.01,  0.02,
      0.03,  0.02, -0.01,
      -0.01,  0.04,  0.01,
      0.02,  0.01,  0.04,
      0.04,  0.03,  0.02
    ),
    nrow = 6L,
    byrow = TRUE,
    dimnames = list(
      NULL,
      asset_names
    )
  )

  prior_covariance <- matrix(
    c(
      0.04, 0.01, 0.00,
      0.01, 0.05, 0.01,
      0.00, 0.01, 0.06
    ),
    nrow = 3L,
    byrow = TRUE,
    dimnames = list(
      asset_names,
      asset_names
    )
  )

  prior <- rba_prior(
    mean = stats::setNames(
      c(0.01, 0.02, 0.03),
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

test_that("rba_posterior_draws returns an rba_posterior_draws object", {
  fit <- make_posterior_draws_fit()

  draws <- rba_posterior_draws(
    fit,
    n = 10L,
    seed = 123
  )

  expect_s3_class(
    draws,
    "rba_posterior_draws"
  )

  expect_named(
    draws,
    c(
      "mean",
      "covariance",
      "posterior",
      "metadata"
    )
  )
})


test_that("rba_posterior_draws returns expected dimensions", {
  fit <- make_posterior_draws_fit()

  draws <- rba_posterior_draws(
    fit,
    n = 25L,
    seed = 123
  )

  expect_equal(
    dim(draws$mean),
    c(25L, 3L)
  )

  expect_equal(
    dim(draws$covariance),
    c(3L, 3L, 25L)
  )
})


test_that("rba_posterior_draws preserves asset names and order", {
  fit <- make_posterior_draws_fit()

  asset_names <- names(
    fit$posterior$mean
  )

  draws <- rba_posterior_draws(
    fit,
    n = 10L,
    seed = 123
  )

  expect_identical(
    colnames(draws$mean),
    asset_names
  )

  expect_identical(
    dimnames(draws$covariance)[[1L]],
    asset_names
  )

  expect_identical(
    dimnames(draws$covariance)[[2L]],
    asset_names
  )
})


test_that("rba_posterior_draws contains finite draws", {
  fit <- make_posterior_draws_fit()

  draws <- rba_posterior_draws(
    fit,
    n = 25L,
    seed = 123
  )

  expect_true(
    all(is.finite(draws$mean))
  )

  expect_true(
    all(is.finite(draws$covariance))
  )
})


test_that("rba_posterior_draws generates positive-definite covariances", {
  fit <- make_posterior_draws_fit()

  draws <- rba_posterior_draws(
    fit,
    n = 25L,
    seed = 123
  )

  for (draw_index in seq_len(draws$metadata$n_draws)) {
    covariance <- draws$covariance[, , draw_index]

    expect_equal(
      covariance,
      t(covariance),
      tolerance = 1e-14
    )

    expect_silent(
      chol(covariance)
    )
  }
})


test_that("rba_posterior_draws stores posterior parameters", {
  fit <- make_posterior_draws_fit()

  draws <- rba_posterior_draws(
    fit,
    n = 10L,
    seed = 123
  )

  expect_identical(
    draws$posterior$mean,
    fit$posterior$mean
  )

  expect_identical(
    draws$posterior$mean_strength,
    fit$posterior$mean_strength
  )

  expect_identical(
    draws$posterior$covariance,
    fit$posterior$covariance
  )

  expect_identical(
    draws$posterior$covariance_strength,
    fit$posterior$covariance_strength
  )
})


test_that("rba_posterior_draws records metadata", {
  fit <- make_posterior_draws_fit()

  draws <- rba_posterior_draws(
    fit,
    n = 25L,
    seed = 123
  )

  expect_identical(
    draws$metadata$n_draws,
    25L
  )

  expect_identical(
    draws$metadata$n_assets,
    3L
  )

  expect_identical(
    draws$metadata$distribution,
    "normal_inverse_wishart"
  )

  expect_identical(
    draws$metadata$sampler,
    "bartlett"
  )

  expect_identical(
    draws$metadata$seed,
    123L
  )
})


test_that("rba_posterior_draws is reproducible with a fixed seed", {
  fit <- make_posterior_draws_fit()

  first <- rba_posterior_draws(
    fit,
    n = 20L,
    seed = 123
  )

  second <- rba_posterior_draws(
    fit,
    n = 20L,
    seed = 123
  )

  expect_identical(
    first,
    second
  )
})


test_that("rba_posterior_draws changes with a different seed", {
  fit <- make_posterior_draws_fit()

  first <- rba_posterior_draws(
    fit,
    n = 20L,
    seed = 123
  )

  second <- rba_posterior_draws(
    fit,
    n = 20L,
    seed = 456
  )

  expect_false(
    identical(
      first$mean,
      second$mean
    )
  )

  expect_false(
    identical(
      first$covariance,
      second$covariance
    )
  )
})


test_that("fixed seed does not modify external RNG state", {
  fit <- make_posterior_draws_fit()

  set.seed(999)

  rng_state_before <- .Random.seed

  rba_posterior_draws(
    fit,
    n = 10L,
    seed = 123
  )

  expect_identical(
    .Random.seed,
    rng_state_before
  )
})


test_that("NULL seed uses the current RNG state normally", {
  fit <- make_posterior_draws_fit()

  set.seed(999)

  rng_state_before <- .Random.seed

  rba_posterior_draws(
    fit,
    n = 10L,
    seed = NULL
  )

  expect_false(
    identical(
      .Random.seed,
      rng_state_before
    )
  )
})


test_that("rba_posterior_draws does not modify fit", {
  fit <- make_posterior_draws_fit()
  fit_before <- fit

  rba_posterior_draws(
    fit,
    n = 10L,
    seed = 123
  )

  expect_identical(
    fit,
    fit_before
  )
})


test_that("rba_posterior_draws validates fit", {
  expect_error(
    rba_posterior_draws(
      matrix(1, 2L, 2L)
    ),
    "rba_fit"
  )
})


test_that("rba_posterior_draws validates n", {
  fit <- make_posterior_draws_fit()

  expect_error(
    rba_posterior_draws(
      fit,
      n = 0
    ),
    "positive whole number"
  )

  expect_error(
    rba_posterior_draws(
      fit,
      n = 1.5
    ),
    "positive whole number"
  )

  expect_error(
    rba_posterior_draws(
      fit,
      n = Inf
    ),
    "positive whole number"
  )
})


test_that("rba_posterior_draws validates seed", {
  fit <- make_posterior_draws_fit()

  expect_error(
    rba_posterior_draws(
      fit,
      seed = -1
    ),
    "non-negative whole number"
  )

  expect_error(
    rba_posterior_draws(
      fit,
      seed = 1.5
    ),
    "non-negative whole number"
  )

  expect_error(
    rba_posterior_draws(
      fit,
      seed = Inf
    ),
    "non-negative whole number"
  )
})


expect_mc_mean <- function(samples, expected, standard_errors = 6) {

  samples <- as.matrix(samples)
  observed <- colMeans(samples)
  monte_carlo_se <- apply(samples, 2L, stats::sd) / sqrt(nrow(samples))
  differences <- abs(observed - expected)

  expect_true(all(differences <= standard_errors * monte_carlo_se))

}


relative_frobenius_error <- function(observed, expected) {
  sqrt(sum((observed - expected)^2)) / sqrt(sum(expected^2))
}


test_that("posterior draws reproduce NIW analytical moments", {
  fit <- make_posterior_draws_fit()
  n_draws <- 25000L
  draws <- rba_posterior_draws(fit, n = n_draws,seed = 123)

  posterior_mean <- fit$posterior$mean
  mean_strength <- fit$posterior$mean_strength
  reference_covariance <- fit$posterior$covariance
  covariance_strength <- fit$posterior$covariance_strength
  n_assets <- length(posterior_mean)

  expect_gt(covariance_strength, n_assets + 3)

  # E[mu] = mu_1
  expect_mc_mean(samples = draws$mean, expected = posterior_mean)

  # E[Sigma]
  covariance_samples <- t(matrix(draws$covariance, nrow = n_assets ^ 2, ncol = n_draws))
  expected_covariance <- covariance_strength / (covariance_strength - n_assets - 1) * reference_covariance

  expect_mc_mean(samples = covariance_samples, expected = as.vector(expected_covariance))

  # E[Sigma^(-1)]
  precision_samples <- vapply(
    seq_len(n_draws),
    function(draw_index) {
      covariance <- draws$covariance[ , , draw_index]
      as.vector(chol2inv(chol(covariance)))
    },
    numeric(n_assets^2))

  precision_samples <- t(precision_samples)
  expected_precision <- chol2inv(chol(reference_covariance))
  expect_mc_mean(samples = precision_samples, expected = as.vector(expected_precision))

  # Cov(mu)
  observed_mean_covariance <- stats::cov(draws$mean)
  expected_mean_covariance <- covariance_strength / (mean_strength * (covariance_strength - n_assets - 1)) * reference_covariance

  expect_lt(
    relative_frobenius_error(
      observed = observed_mean_covariance,
      expected = expected_mean_covariance
    ),
    0.05
  )
})

make_posterior_draws_boundary_fit <- function() {
  asset_names <- c(
    "asset_a",
    "asset_b",
    "asset_c"
  )

  returns <- matrix(
    c(
      0.01,
      0.02,
      0.03
    ),
    nrow = 1L,
    dimnames = list(
      NULL,
      asset_names
    )
  )

  prior_covariance <- diag(
    c(
      0.04,
      0.05,
      0.06
    )
  )

  dimnames(prior_covariance) <- list(
    asset_names,
    asset_names
  )

  prior <- rba_prior(
    mean = stats::setNames(
      c(
        0.01,
        0.02,
        0.03
      ),
      asset_names
    ),
    covariance = prior_covariance,
    mean_weight = 0.5,
    covariance_weight = 0.7
  )

  rba_fit(
    returns = returns,
    prior = prior
  )
}

test_that("posterior draws work when covariance expectation does not exist", {
  fit <- make_posterior_draws_boundary_fit()

  covariance_strength <- fit$posterior$covariance_strength
  n_assets <- length(
    fit$posterior$mean
  )

  expect_gt(
    covariance_strength,
    n_assets - 1
  )

  expect_lte(
    covariance_strength,
    n_assets + 1
  )

  draws <- rba_posterior_draws(
    fit,
    n = 100L,
    seed = 123
  )

  expect_s3_class(
    draws,
    "rba_posterior_draws"
  )

  expect_equal(
    dim(draws$mean),
    c(100L, 3L)
  )

  expect_equal(
    dim(draws$covariance),
    c(3L, 3L, 100L)
  )

  expect_true(
    all(is.finite(draws$mean))
  )

  expect_true(
    all(is.finite(draws$covariance))
  )

  for (draw_index in seq_len(draws$metadata$n_draws)) {
    expect_silent(
      chol(
        draws$covariance[
          ,
          ,
          draw_index
        ]
      )
    )
  }
})

test_that("print.rba_posterior_draws identifies object class", {
  fit <- make_posterior_draws_fit()

  draws <- rba_posterior_draws(
    fit,
    n = 10L,
    seed = 123
  )

  output <- cli::cli_fmt({
    print(draws)
  })

  expect_true(
    any(
      grepl(
        "rba_posterior_draws",
        output,
        fixed = TRUE
      )
    )
  )
})


test_that("print.rba_posterior_draws reports draw and asset counts", {
  fit <- make_posterior_draws_fit()

  draws <- rba_posterior_draws(
    fit,
    n = 1250L,
    seed = 123
  )

  output <- cli::cli_fmt({
    print(draws)
  })

  expect_true(
    any(
      grepl(
        "Draws:",
        output,
        fixed = TRUE
      ) &
        grepl(
          "1,250",
          output,
          fixed = TRUE
        )
    )
  )

  expect_true(
    any(
      grepl(
        "Assets:",
        output,
        fixed = TRUE
      ) &
        grepl(
          "3",
          output,
          fixed = TRUE
        )
    )
  )
})


test_that("print.rba_posterior_draws reports posterior representation", {
  fit <- make_posterior_draws_fit()

  draws <- rba_posterior_draws(
    fit,
    n = 10L,
    seed = 123
  )

  output <- cli::cli_fmt({
    print(draws)
  })

  expect_true(
    any(
      grepl(
        "normal-inverse-Wishart",
        output,
        fixed = TRUE
      )
    )
  )

  expect_true(
    any(
      grepl(
        "Bartlett",
        output,
        fixed = TRUE
      )
    )
  )
})


test_that("print.rba_posterior_draws reports component dimensions", {
  fit <- make_posterior_draws_fit()

  draws <- rba_posterior_draws(
    fit,
    n = 1250L,
    seed = 123
  )

  output <- cli::cli_fmt({
    print(draws)
  })

  expect_true(
    any(
      grepl(
        "Mean:",
        output,
        fixed = TRUE
      ) &
        grepl(
          "1,250 x 3",
          output,
          fixed = TRUE
        )
    )
  )

  expect_true(
    any(
      grepl(
        "Covariance:",
        output,
        fixed = TRUE
      ) &
        grepl(
          "3 x 3 x 1,250",
          output,
          fixed = TRUE
        )
    )
  )
})


test_that("print.rba_posterior_draws does not print individual draws", {
  fit <- make_posterior_draws_fit()

  draws <- rba_posterior_draws(
    fit,
    n = 100L,
    seed = 123
  )

  output <- cli::cli_fmt({
    print(draws)
  })

  expect_lt(
    length(output),
    20L
  )
})

test_that("summary.rba_posterior_draws returns expected class", {
  fit <- make_posterior_draws_fit()

  draws <- rba_posterior_draws(
    fit,
    n = 100L,
    seed = 123
  )

  result <- summary(draws)

  expect_s3_class(
    result,
    "summary_rba_posterior_draws"
  )

  expect_named(
    result,
    c(
      "posterior",
      "moments",
      "simulation"
    )
  )
})


test_that("summary.rba_posterior_draws stores posterior specification", {
  fit <- make_posterior_draws_fit()

  draws <- rba_posterior_draws(
    fit,
    n = 100L,
    seed = 123
  )

  result <- summary(draws)

  expect_identical(
    result$posterior$mean_strength,
    fit$posterior$mean_strength
  )

  expect_identical(
    result$posterior$covariance_strength,
    fit$posterior$covariance_strength
  )

  expect_identical(
    result$posterior$n_assets,
    length(fit$posterior$mean)
  )
})


test_that("summary.rba_posterior_draws reports moment availability", {
  fit <- make_posterior_draws_fit()

  draws <- rba_posterior_draws(
    fit,
    n = 100L,
    seed = 123
  )

  result <- summary(draws)

  expect_s3_class(
    result$moments,
    "tbl_df"
  )

  expect_named(
    result$moments,
    c(
      "quantity",
      "available",
      "condition"
    )
  )

  expect_identical(
    result$moments$quantity,
    c(
      "E[Sigma^(-1)]",
      "E[mu]",
      "Cov(mu)",
      "E[Sigma]",
      "Var(Sigma)"
    )
  )
})


test_that("moment availability follows NIW existence conditions", {
  result <- posterior_moment_availability(
    covariance_strength = 3.5,
    n_assets = 3L
  )

  expect_identical(
    result$available,
    c(
      TRUE,
      TRUE,
      FALSE,
      FALSE,
      FALSE
    )
  )
})


test_that("moment availability changes at theoretical boundaries", {
  n_assets <- 3L

  just_above_distribution_boundary <-
    posterior_moment_availability(
      covariance_strength = 2.5,
      n_assets = n_assets
    )

  expect_identical(
    just_above_distribution_boundary$available,
    c(
      TRUE,
      FALSE,
      FALSE,
      FALSE,
      FALSE
    )
  )

  above_mean_boundary <- posterior_moment_availability(
    covariance_strength = 3.5,
    n_assets = n_assets
  )

  expect_identical(
    above_mean_boundary$available,
    c(
      TRUE,
      TRUE,
      FALSE,
      FALSE,
      FALSE
    )
  )

  above_covariance_boundary <- posterior_moment_availability(
    covariance_strength = 4.5,
    n_assets = n_assets
  )

  expect_identical(
    above_covariance_boundary$available,
    c(
      TRUE,
      TRUE,
      TRUE,
      TRUE,
      FALSE
    )
  )

  above_second_moment_boundary <-
    posterior_moment_availability(
      covariance_strength = 6.5,
      n_assets = n_assets
    )

  expect_true(
    all(above_second_moment_boundary$available)
  )
})


test_that("summary handles posterior without covariance expectation", {
  fit <- make_posterior_draws_boundary_fit()

  draws <- rba_posterior_draws(
    fit,
    n = 100L,
    seed = 123
  )

  result <- summary(draws)

  covariance_mean <- result$moments[
    result$moments$quantity == "E[Sigma]",
  ]

  mean_covariance <- result$moments[
    result$moments$quantity == "Cov(mu)",
  ]

  expect_false(
    covariance_mean$available
  )

  expect_false(
    mean_covariance$available
  )
})


test_that("summary.rba_posterior_draws records simulation information", {
  fit <- make_posterior_draws_fit()

  draws <- rba_posterior_draws(
    fit,
    n = 250L,
    seed = 123
  )

  result <- summary(draws)

  expect_identical(
    result$simulation$n_draws,
    250L
  )

  expect_identical(
    result$simulation$seed,
    123L
  )

  expect_identical(
    result$simulation$sampler,
    "bartlett"
  )
})


test_that("print.summary_rba_posterior_draws reports posterior information", {
  fit <- make_posterior_draws_fit()

  draws <- rba_posterior_draws(
    fit,
    n = 250L,
    seed = 123
  )

  result <- summary(draws)

  output <- cli::cli_fmt({
    print(result)
  })

  expect_true(
    any(
      grepl(
        "Posterior",
        output,
        fixed = TRUE
      )
    )
  )

  expect_true(
    any(
      grepl(
        "Mean strength:",
        output,
        fixed = TRUE
      )
    )
  )

  expect_true(
    any(
      grepl(
        "Covariance strength:",
        output,
        fixed = TRUE
      )
    )
  )
})


test_that("print.summary_rba_posterior_draws reports moment availability", {
  fit <- make_posterior_draws_boundary_fit()

  draws <- rba_posterior_draws(
    fit,
    n = 100L,
    seed = 123
  )

  result <- summary(draws)

  output <- cli::cli_fmt({
    print(result)
  })

  expect_true(
    any(
      grepl(
        "Moment availability",
        output,
        fixed = TRUE
      )
    )
  )

  expect_true(
    any(
      grepl(
        "E[Sigma]",
        output,
        fixed = TRUE
      ) &
        grepl(
          "unavailable",
          output,
          fixed = TRUE
        )
    )
  )
})


test_that("print.summary_rba_posterior_draws reports simulation metadata", {
  fit <- make_posterior_draws_fit()

  draws <- rba_posterior_draws(
    fit,
    n = 1250L,
    seed = 123
  )

  result <- summary(draws)

  output <- cli::cli_fmt({
    print(result)
  })

  expect_true(
    any(
      grepl(
        "1,250",
        output,
        fixed = TRUE
      )
    )
  )

  expect_true(
    any(
      grepl(
        "Bartlett",
        output,
        fixed = TRUE
      )
    )
  )

  expect_true(
    any(
      grepl(
        "123",
        output,
        fixed = TRUE
      )
    )
  )
})


test_that("summary and print do not modify posterior draws", {
  fit <- make_posterior_draws_fit()

  draws <- rba_posterior_draws(
    fit,
    n = 100L,
    seed = 123
  )

  draws_before <- draws

  result <- summary(draws)

  cli::cli_fmt({
    print(result)
  })

  expect_identical(
    draws,
    draws_before
  )
})


test_that("print.summary_rba_posterior_draws returns invisibly", {
  fit <- make_posterior_draws_fit()

  draws <- rba_posterior_draws(
    fit,
    n = 100L,
    seed = 123
  )

  result <- summary(draws)

  printed <- cli::cli_fmt({
    returned <- print(result)
  })

  expect_identical(
    returned,
    result
  )

  expect_true(
    length(printed) > 0L
  )
})
