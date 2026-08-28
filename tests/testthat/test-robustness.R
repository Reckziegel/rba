test_that("compute_mean_uncertainty uses posterior mean as center", {
  asset_names <- c(
    "asset_a",
    "asset_b",
    "asset_c"
  )

  posterior_mean <- stats::setNames(
    c(0.01, 0.02, 0.03),
    asset_names
  )

  reference_covariance <- diag(
    c(0.04, 0.05, 0.06)
  )

  dimnames(reference_covariance) <- list(
    asset_names,
    asset_names
  )

  result <- compute_mean_uncertainty(
    posterior_mean = posterior_mean,
    mean_strength = 20,
    reference_covariance = reference_covariance,
    covariance_strength = 10,
    level = 0.10
  )

  expect_identical(
    result$center,
    posterior_mean
  )
})


test_that("compute_mean_uncertainty uses correct NIW marginal covariance", {
  posterior_mean <- c(
    0.01,
    0.02,
    0.03
  )

  reference_covariance <- matrix(
    c(
      0.04, 0.01, 0.00,
      0.01, 0.05, 0.01,
      0.00, 0.01, 0.06
    ),
    nrow = 3L,
    byrow = TRUE
  )

  mean_strength <- 20
  covariance_strength <- 10
  n_assets <- 3L

  expected_dispersion <-
    covariance_strength /
    (
      mean_strength *
        (
          covariance_strength -
            n_assets -
            1
        )
    ) *
    reference_covariance

  result <- compute_mean_uncertainty(
    posterior_mean = posterior_mean,
    mean_strength = mean_strength,
    reference_covariance = reference_covariance,
    covariance_strength = covariance_strength,
    level = 0.10
  )

  expect_equal(
    result$dispersion,
    expected_dispersion,
    tolerance = 1e-14
  )
})


test_that("compute_mean_uncertainty uses correct Student t degrees of freedom", {
  posterior_mean <- c(
    0.01,
    0.02,
    0.03
  )

  covariance_strength <- 10

  result <- compute_mean_uncertainty(
    posterior_mean = posterior_mean,
    mean_strength = 20,
    reference_covariance = diag(3L),
    covariance_strength = covariance_strength,
    level = 0.10
  )

  expect_equal(
    result$degrees_of_freedom,
    covariance_strength -
      length(posterior_mean) +
      1
  )
})


test_that("compute_mean_uncertainty calibrates radius from multivariate t", {
  n_assets <- 3L
  covariance_strength <- 10
  level <- 0.10

  degrees_of_freedom <-
    covariance_strength -
    n_assets +
    1

  expected_radius_squared <-
    n_assets *
    (degrees_of_freedom - 2) /
    degrees_of_freedom *
    stats::qf(
      level,
      df1 = n_assets,
      df2 = degrees_of_freedom
    )

  result <- compute_mean_uncertainty(
    posterior_mean = rep(0, n_assets),
    mean_strength = 20,
    reference_covariance = diag(n_assets),
    covariance_strength = covariance_strength,
    level = level
  )

  expect_equal(
    result$radius_squared,
    expected_radius_squared,
    tolerance = 1e-14
  )

  expect_equal(
    result$radius,
    sqrt(expected_radius_squared),
    tolerance = 1e-14
  )
})


test_that("larger mean uncertainty level produces a larger ellipsoid", {
  arguments <- list(
    posterior_mean = c(0.01, 0.02, 0.03),
    mean_strength = 20,
    reference_covariance = diag(3L),
    covariance_strength = 10
  )

  small <- do.call(
    compute_mean_uncertainty,
    c(
      arguments,
      list(level = 0.05)
    )
  )

  medium <- do.call(
    compute_mean_uncertainty,
    c(
      arguments,
      list(level = 0.10)
    )
  )

  large <- do.call(
    compute_mean_uncertainty,
    c(
      arguments,
      list(level = 0.25)
    )
  )

  expect_lt(
    small$radius,
    medium$radius
  )

  expect_lt(
    medium$radius,
    large$radius
  )
})


test_that("mean uncertainty dispersion is positive definite", {
  reference_covariance <- matrix(
    c(
      1.50, 0.30, 0.10,
      0.30, 0.80, 0.20,
      0.10, 0.20, 1.20
    ),
    nrow = 3L,
    byrow = TRUE
  )

  result <- compute_mean_uncertainty(
    posterior_mean = rep(0, 3L),
    mean_strength = 20,
    reference_covariance = reference_covariance,
    covariance_strength = 10,
    level = 0.10
  )

  expect_equal(
    result$dispersion,
    t(result$dispersion),
    tolerance = 1e-14
  )

  expect_silent(
    chol(result$dispersion)
  )
})


test_that("compute_mean_uncertainty preserves asset names and order", {
  asset_names <- c(
    "asset_c",
    "asset_a",
    "asset_b"
  )

  posterior_mean <- stats::setNames(
    c(0.03, 0.01, 0.02),
    asset_names
  )

  reference_covariance <- diag(
    c(0.06, 0.04, 0.05)
  )

  dimnames(reference_covariance) <- list(
    asset_names,
    asset_names
  )

  result <- compute_mean_uncertainty(
    posterior_mean = posterior_mean,
    mean_strength = 20,
    reference_covariance = reference_covariance,
    covariance_strength = 10,
    level = 0.10
  )

  expect_identical(
    names(result$center),
    asset_names
  )

  expect_identical(
    rownames(result$dispersion),
    asset_names
  )

  expect_identical(
    colnames(result$dispersion),
    asset_names
  )
})


test_that("compute_mean_uncertainty records its calibration", {
  result <- compute_mean_uncertainty(
    posterior_mean = c(0.01, 0.02, 0.03),
    mean_strength = 20,
    reference_covariance = diag(3L),
    covariance_strength = 10,
    level = 0.10
  )

  expect_identical(
    result$level,
    0.10
  )

  expect_identical(
    result$dimension,
    3L
  )

  expect_identical(
    result$calibration,
    "multivariate_t_exact"
  )
})


test_that("compute_mean_uncertainty requires posterior covariance of mu to exist", {
  n_assets <- 3L

  expect_error(
    compute_mean_uncertainty(
      posterior_mean = rep(0, n_assets),
      mean_strength = 20,
      reference_covariance = diag(n_assets),
      covariance_strength = n_assets + 1,
      level = 0.10
    ),
    "does not exist"
  )

  expect_silent(
    compute_mean_uncertainty(
      posterior_mean = rep(0, n_assets),
      mean_strength = 20,
      reference_covariance = diag(n_assets),
      covariance_strength = n_assets + 1.01,
      level = 0.10
    )
  )
})


test_that("validate_uncertainty_level requires probability strictly inside unit interval", {
  expect_equal(
    validate_uncertainty_level(0.10),
    0.10
  )

  expect_error(
    validate_uncertainty_level(0),
    "strictly between 0 and 1"
  )

  expect_error(
    validate_uncertainty_level(1),
    "strictly between 0 and 1"
  )

  expect_error(
    validate_uncertainty_level(-0.10),
    "strictly between 0 and 1"
  )

  expect_error(
    validate_uncertainty_level(1.10),
    "strictly between 0 and 1"
  )

  expect_error(
    validate_uncertainty_level(NA_real_),
    "strictly between 0 and 1"
  )
})


compute_mahalanobis_squared <- function(
    samples,
    center,
    dispersion
) {
  centered <- sweep(
    samples,
    MARGIN = 2L,
    STATS = center,
    FUN = "-"
  )

  lower_cholesky <- t(
    chol(dispersion)
  )

  standardized <- forwardsolve(
    lower_cholesky,
    t(centered)
  )

  colSums(
    standardized^2
  )
}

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

test_that("mean uncertainty ellipsoid has requested posterior coverage", {
  fit <- make_posterior_draws_fit()

  n_draws <- 15000L
  level <- 0.10

  draws <- rba_posterior_draws(
    fit,
    n = n_draws,
    seed = 123
  )

  uncertainty <- compute_mean_uncertainty(
    posterior_mean = fit$posterior$mean,
    mean_strength = fit$posterior$mean_strength,
    reference_covariance = fit$posterior$covariance,
    covariance_strength = fit$posterior$covariance_strength,
    level = level
  )

  mahalanobis_squared <- compute_mahalanobis_squared(
    samples = draws$mean,
    center = uncertainty$center,
    dispersion = uncertainty$dispersion
  )

  observed_coverage <- mean(
    mahalanobis_squared <= uncertainty$radius_squared
  )

  monte_carlo_se <- sqrt(
    level * (1 - level) / n_draws
  )

  expect_lt(
    abs(observed_coverage - level),
    6 * monte_carlo_se
  )
})

test_that("mean uncertainty calibration works across posterior levels", {
  fit <- make_posterior_draws_fit()

  n_draws <- 15000L

  draws <- rba_posterior_draws(
    fit,
    n = n_draws,
    seed = 123
  )

  levels <- c(
    0.10,
    0.50
  )

  for (level in levels) {
    uncertainty <- compute_mean_uncertainty(
      posterior_mean = fit$posterior$mean,
      mean_strength = fit$posterior$mean_strength,
      reference_covariance = fit$posterior$covariance,
      covariance_strength = fit$posterior$covariance_strength,
      level = level
    )

    mahalanobis_squared <- compute_mahalanobis_squared(
      samples = draws$mean,
      center = uncertainty$center,
      dispersion = uncertainty$dispersion
    )

    observed_coverage <- mean(
      mahalanobis_squared <= uncertainty$radius_squared
    )

    monte_carlo_se <- sqrt(
      level * (1 - level) / n_draws
    )

    expect_lt(
      abs(observed_coverage - level),
      6 * monte_carlo_se
    )
  }
})

test_that("vech_matrix stacks lower triangle by columns", {
  matrix <- matrix(
    c(
      1, 2, 3,
      2, 4, 5,
      3, 5, 6
    ),
    nrow = 3L,
    byrow = TRUE
  )

  result <- vech_matrix(
    matrix
  )

  expect_identical(
    unname(result),
    c(
      1,
      2,
      3,
      4,
      5,
      6
    )
  )
})


test_that("vech_matrix works for a one-dimensional matrix", {
  matrix <- matrix(
    2.5,
    nrow = 1L,
    ncol = 1L
  )

  expect_identical(
    unname(vech_matrix(matrix)),
    2.5
  )
})


test_that("vech_matrix validates square numeric matrices", {
  expect_error(
    vech_matrix(
      c(1, 2, 3)
    ),
    "square numeric matrix"
  )

  expect_error(
    vech_matrix(
      matrix(
        1:6,
        nrow = 2L
      )
    ),
    "square numeric matrix"
  )
})


test_that("vech_matrix requires finite entries", {
  matrix <- diag(
    2L
  )

  matrix[1L, 1L] <- Inf

  expect_error(
    vech_matrix(matrix),
    "finite"
  )
})


test_that("vech_matrix requires symmetry", {
  matrix <- matrix(
    c(
      1, 2,
      3, 4
    ),
    nrow = 2L,
    byrow = TRUE
  )

  expect_error(
    vech_matrix(matrix),
    "symmetric"
  )
})


test_that("duplication_matrix has expected dimensions", {
  expect_equal(
    dim(duplication_matrix(1L)),
    c(1L, 1L)
  )

  expect_equal(
    dim(duplication_matrix(2L)),
    c(4L, 3L)
  )

  expect_equal(
    dim(duplication_matrix(3L)),
    c(9L, 6L)
  )

  expect_equal(
    dim(duplication_matrix(5L)),
    c(25L, 15L)
  )
})


test_that("duplication_matrix reproduces vec from vech", {
  matrix <- matrix(
    c(
      1.5, 0.3, 0.1,
      0.3, 0.8, 0.2,
      0.1, 0.2, 1.2
    ),
    nrow = 3L,
    byrow = TRUE
  )

  duplication <- duplication_matrix(
    3L
  )

  observed <- drop(
    duplication %*%
      vech_matrix(matrix)
  )

  expected <- as.vector(
    matrix
  )

  expect_equal(
    observed,
    expected,
    tolerance = 0
  )
})


test_that("duplication_matrix reproduces arbitrary symmetric matrices", {
  set.seed(123)

  for (n_assets in seq_len(6L)) {
    matrix <- matrix(
      stats::rnorm(n_assets^2),
      nrow = n_assets
    )

    matrix <- (
      matrix +
        t(matrix)
    ) / 2

    duplication <- duplication_matrix(
      n_assets
    )

    reconstructed <- drop(
      duplication %*%
        vech_matrix(matrix)
    )

    expect_equal(
      reconstructed,
      as.vector(matrix),
      tolerance = 0
    )
  }
})


test_that("duplication_matrix has full column rank", {
  for (n_assets in seq_len(6L)) {
    duplication <- duplication_matrix(
      n_assets
    )

    n_unique <- n_assets *
      (n_assets + 1L) /
      2L

    expect_identical(
      qr(duplication)$rank,
      as.integer(n_unique)
    )
  }
})


test_that("duplication_matrix columns duplicate off-diagonal entries", {
  duplication <- duplication_matrix(
    3L
  )

  column_sums <- colSums(
    duplication
  )

  expect_identical(
    unname(column_sums),
    c(
      1,
      2,
      2,
      1,
      2,
      1
    )
  )
})


test_that("duplication_matrix validates number of assets", {
  expect_error(
    duplication_matrix(0),
    "positive whole number"
  )

  expect_error(
    duplication_matrix(-1),
    "positive whole number"
  )

  expect_error(
    duplication_matrix(2.5),
    "positive whole number"
  )

  expect_error(
    duplication_matrix(NA_real_),
    "positive whole number"
  )

  expect_error(
    duplication_matrix(Inf),
    "positive whole number"
  )
})

test_that("vech dispersion kernel matches duplication matrix formula", {
  reference_covariance <- matrix(
    c(
      1.50, 0.30, 0.10,
      0.30, 0.80, 0.20,
      0.10, 0.20, 1.20
    ),
    nrow = 3L,
    byrow = TRUE
  )

  n_assets <- nrow(
    reference_covariance
  )

  duplication <- duplication_matrix(
    n_assets
  )

  precision <- chol2inv(
    chol(reference_covariance)
  )

  curvature <- crossprod(
    duplication,
    kronecker(
      precision,
      precision
    ) %*%
      duplication
  )

  expected <- solve(
    curvature
  )

  observed <- compute_vech_dispersion_kernel(
    reference_covariance
  )

  expect_equal(
    observed,
    expected,
    tolerance = 1e-12
  )
})

test_that("covariance uncertainty center is inverse-Wishart mode", {
  reference_covariance <- matrix(
    c(
      1.50, 0.30,
      0.30, 0.80
    ),
    nrow = 2L,
    byrow = TRUE
  )

  covariance_strength <- 8
  n_assets <- 2L

  expected_center <-
    covariance_strength /
    (
      covariance_strength +
        n_assets +
        1
    ) *
    reference_covariance

  result <- compute_covariance_uncertainty_geometry(
    reference_covariance = reference_covariance,
    covariance_strength = covariance_strength
  )

  expect_equal(
    result$center,
    expected_center,
    tolerance = 1e-14
  )
})

test_that("covariance uncertainty uses correct modal dispersion", {
  reference_covariance <- matrix(
    c(
      1.50, 0.30,
      0.30, 0.80
    ),
    nrow = 2L,
    byrow = TRUE
  )

  covariance_strength <- 8
  n_assets <- 2L

  expected_kernel <- compute_vech_dispersion_kernel(
    reference_covariance
  )

  expected_multiplier <-
    2 * covariance_strength^2 /
    (
      covariance_strength +
        n_assets +
        1
    )^3

  result <- compute_covariance_uncertainty_geometry(
    reference_covariance = reference_covariance,
    covariance_strength = covariance_strength
  )

  expect_equal(
    result$dispersion,
    expected_multiplier * expected_kernel,
    tolerance = 1e-14
  )
})

test_that("covariance modal dispersion is symmetric positive definite", {
  reference_covariance <- matrix(
    c(
      1.50, 0.30, 0.10,
      0.30, 0.80, 0.20,
      0.10, 0.20, 1.20
    ),
    nrow = 3L,
    byrow = TRUE
  )

  result <- compute_covariance_uncertainty_geometry(
    reference_covariance = reference_covariance,
    covariance_strength = 8
  )

  expect_equal(
    result$dispersion,
    t(result$dispersion),
    tolerance = 1e-14
  )

  expect_silent(
    chol(result$dispersion)
  )
})

test_that("covariance uncertainty has vech dimension", {
  for (n_assets in seq_len(6L)) {
    result <- compute_covariance_uncertainty_geometry(
      reference_covariance = diag(n_assets),
      covariance_strength = n_assets + 5
    )

    expected_dimension <-
      n_assets *
      (n_assets + 1L) /
      2L

    expect_identical(
      result$dimension,
      as.integer(expected_dimension)
    )

    expect_equal(
      dim(result$dispersion),
      c(
        expected_dimension,
        expected_dimension
      )
    )
  }
})

test_that("covariance uncertainty preserves asset names", {
  asset_names <- c(
    "asset_c",
    "asset_a",
    "asset_b"
  )

  reference_covariance <- matrix(
    c(
      1.50, 0.30, 0.10,
      0.30, 0.80, 0.20,
      0.10, 0.20, 1.20
    ),
    nrow = 3L,
    byrow = TRUE,
    dimnames = list(
      asset_names,
      asset_names
    )
  )

  result <- compute_covariance_uncertainty_geometry(
    reference_covariance = reference_covariance,
    covariance_strength = 8
  )

  expect_identical(
    rownames(result$center),
    asset_names
  )

  expect_identical(
    colnames(result$center),
    asset_names
  )

  expected_parameter_names <- c(
    "asset_c__asset_c",
    "asset_a__asset_c",
    "asset_b__asset_c",
    "asset_a__asset_a",
    "asset_b__asset_a",
    "asset_b__asset_b"
  )

  expect_identical(
    rownames(result$dispersion),
    expected_parameter_names
  )

  expect_identical(
    colnames(result$dispersion),
    expected_parameter_names
  )
})

test_that("covariance modal geometry exists without covariance expectation", {
  n_assets <- 3L
  covariance_strength <- 2.5

  expect_gt(
    covariance_strength,
    n_assets - 1
  )

  expect_lte(
    covariance_strength,
    n_assets + 1
  )

  result <- compute_covariance_uncertainty_geometry(
    reference_covariance = diag(n_assets),
    covariance_strength = covariance_strength
  )

  expect_silent(
    chol(result$center)
  )

  expect_silent(
    chol(result$dispersion)
  )

  expect_identical(
    result$location,
    "mode"
  )

  expect_identical(
    result$dispersion_type,
    "modal"
  )
})

test_that("covariance uncertainty records its representation", {
  result <- compute_covariance_uncertainty_geometry(
    reference_covariance = diag(3L),
    covariance_strength = 8
  )

  expect_identical(
    result$dimension,
    6L
  )

  expect_identical(
    result$parameterization,
    "vech"
  )

  expect_identical(
    result$location,
    "mode"
  )

  expect_identical(
    result$dispersion_type,
    "modal"
  )
})


test_that("covariance uncertainty enforces inverse-Wishart existence", {
  n_assets <- 3L

  expect_error(
    compute_covariance_uncertainty_geometry(
      reference_covariance = diag(n_assets),
      covariance_strength = n_assets - 1
    ),
    "must be greater than"
  )

  expect_silent(
    compute_covariance_uncertainty_geometry(
      reference_covariance = diag(n_assets),
      covariance_strength = n_assets - 1 + 0.01
    )
  )
})

test_that("covariance uncertainty uses chi-square calibration", {
  dimension <- 6L
  level <- 0.10

  result <- calibrate_covariance_uncertainty(
    dimension = dimension,
    level = level
  )

  expected_radius_squared <- stats::qchisq(
    level,
    df = dimension
  )

  expect_equal(
    result$radius_squared,
    expected_radius_squared,
    tolerance = 1e-14
  )

  expect_equal(
    result$radius,
    sqrt(expected_radius_squared),
    tolerance = 1e-14
  )

  expect_identical(
    result$calibration,
    "chi_square_approximation"
  )
})


test_that("covariance uncertainty radius grows with posterior level", {
  dimension <- 6L

  small <- calibrate_covariance_uncertainty(
    dimension = dimension,
    level = 0.05
  )

  medium <- calibrate_covariance_uncertainty(
    dimension = dimension,
    level = 0.10
  )

  large <- calibrate_covariance_uncertainty(
    dimension = dimension,
    level = 0.50
  )

  expect_lt(
    small$radius,
    medium$radius
  )

  expect_lt(
    medium$radius,
    large$radius
  )
})


test_that("covariance uncertainty calibration depends on vech dimension", {
  level <- 0.10

  low_dimension <- calibrate_covariance_uncertainty(
    dimension = 3L,
    level = level
  )

  high_dimension <- calibrate_covariance_uncertainty(
    dimension = 10L,
    level = level
  )

  expect_lt(
    low_dimension$radius_squared,
    high_dimension$radius_squared
  )
})


test_that("compute_covariance_uncertainty combines geometry and calibration", {
  reference_covariance <- matrix(
    c(
      1.50, 0.30, 0.10,
      0.30, 0.80, 0.20,
      0.10, 0.20, 1.20
    ),
    nrow = 3L,
    byrow = TRUE
  )

  covariance_strength <- 8
  level <- 0.10

  geometry <- compute_covariance_uncertainty_geometry(
    reference_covariance = reference_covariance,
    covariance_strength = covariance_strength
  )

  result <- compute_covariance_uncertainty(
    reference_covariance = reference_covariance,
    covariance_strength = covariance_strength,
    level = level
  )

  expect_identical(
    result$center,
    geometry$center
  )

  expect_identical(
    result$dispersion,
    geometry$dispersion
  )

  expect_identical(
    result$dimension,
    geometry$dimension
  )

  expect_equal(
    result$radius_squared,
    stats::qchisq(
      level,
      df = geometry$dimension
    ),
    tolerance = 1e-14
  )
})


test_that("compute_covariance_uncertainty records uncertainty specification", {
  result <- compute_covariance_uncertainty(
    reference_covariance = diag(3L),
    covariance_strength = 8,
    level = 0.10
  )

  expect_identical(
    result$level,
    0.10
  )

  expect_identical(
    result$dimension,
    6L
  )

  expect_identical(
    result$parameterization,
    "vech"
  )

  expect_identical(
    result$location,
    "mode"
  )

  expect_identical(
    result$dispersion_type,
    "modal"
  )

  expect_identical(
    result$calibration,
    "chi_square_approximation"
  )
})


test_that("covariance uncertainty preserves names through calibration", {
  asset_names <- c(
    "asset_c",
    "asset_a",
    "asset_b"
  )

  reference_covariance <- matrix(
    c(
      1.50, 0.30, 0.10,
      0.30, 0.80, 0.20,
      0.10, 0.20, 1.20
    ),
    nrow = 3L,
    byrow = TRUE,
    dimnames = list(
      asset_names,
      asset_names
    )
  )

  result <- compute_covariance_uncertainty(
    reference_covariance = reference_covariance,
    covariance_strength = 8,
    level = 0.10
  )

  expect_identical(
    rownames(result$center),
    asset_names
  )

  expect_identical(
    colnames(result$center),
    asset_names
  )

  expected_parameter_names <- c(
    "asset_c__asset_c",
    "asset_a__asset_c",
    "asset_b__asset_c",
    "asset_a__asset_a",
    "asset_b__asset_a",
    "asset_b__asset_b"
  )

  expect_identical(
    rownames(result$dispersion),
    expected_parameter_names
  )

  expect_identical(
    colnames(result$dispersion),
    expected_parameter_names
  )
})


test_that("covariance uncertainty remains available without E[Sigma]", {
  n_assets <- 3L
  covariance_strength <- 2.5

  expect_gt(
    covariance_strength,
    n_assets - 1
  )

  expect_lte(
    covariance_strength,
    n_assets + 1
  )

  result <- compute_covariance_uncertainty(
    reference_covariance = diag(n_assets),
    covariance_strength = covariance_strength,
    level = 0.10
  )

  expect_true(
    is.finite(result$radius)
  )

  expect_true(
    result$radius > 0
  )

  expect_silent(
    chol(result$center)
  )

  expect_silent(
    chol(result$dispersion)
  )
})


test_that("covariance uncertainty validates posterior level", {
  expect_error(
    compute_covariance_uncertainty(
      reference_covariance = diag(3L),
      covariance_strength = 8,
      level = 0
    ),
    "strictly between 0 and 1"
  )

  expect_error(
    compute_covariance_uncertainty(
      reference_covariance = diag(3L),
      covariance_strength = 8,
      level = 1
    ),
    "strictly between 0 and 1"
  )
})


test_that("covariance uncertainty dimension validation is strict", {
  expect_identical(
    validate_uncertainty_dimension(6),
    6L
  )

  expect_error(
    validate_uncertainty_dimension(0),
    "positive whole number"
  )

  expect_error(
    validate_uncertainty_dimension(2.5),
    "positive whole number"
  )

  expect_error(
    validate_uncertainty_dimension(NA_real_),
    "positive whole number"
  )
})

make_robustness_fit <- function() {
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

test_that("rba_robustness returns an rba_robustness object", {
  fit <- make_robustness_fit()

  robustness <- rba_robustness(
    fit
  )

  expect_s3_class(
    robustness,
    "rba_robustness"
  )

  expect_named(
    robustness,
    c(
      "mean",
      "covariance",
      "posterior",
      "metadata"
    )
  )
})


test_that("rba_robustness matches underlying uncertainty constructions", {
  fit <- make_robustness_fit()

  mean_level <- 0.10
  covariance_level <- 0.20

  expected_mean <- compute_mean_uncertainty(
    posterior_mean = fit$posterior$mean,
    mean_strength = fit$posterior$mean_strength,
    reference_covariance = fit$posterior$covariance,
    covariance_strength = fit$posterior$covariance_strength,
    level = mean_level
  )

  expected_covariance <- compute_covariance_uncertainty(
    reference_covariance = fit$posterior$covariance,
    covariance_strength = fit$posterior$covariance_strength,
    level = covariance_level
  )

  robustness <- rba_robustness(
    fit,
    mean_level = mean_level,
    covariance_level = covariance_level
  )

  expect_identical(
    robustness$mean,
    expected_mean
  )

  expect_identical(
    robustness$covariance,
    expected_covariance
  )
})


test_that("rba_robustness uses requested uncertainty levels", {
  fit <- make_robustness_fit()

  robustness <- rba_robustness(
    fit,
    mean_level = 0.15,
    covariance_level = 0.25
  )

  expect_identical(
    robustness$mean$level,
    0.15
  )

  expect_identical(
    robustness$covariance$level,
    0.25
  )
})


test_that("rba_robustness records distinct calibration methods", {
  fit <- make_robustness_fit()

  robustness <- rba_robustness(
    fit
  )

  expect_identical(
    robustness$mean$calibration,
    "multivariate_t_exact"
  )

  expect_identical(
    robustness$covariance$calibration,
    "chi_square_approximation"
  )
})


test_that("rba_robustness stores posterior strengths", {
  fit <- make_robustness_fit()

  robustness <- rba_robustness(
    fit
  )

  expect_identical(
    robustness$posterior$mean_strength,
    fit$posterior$mean_strength
  )

  expect_identical(
    robustness$posterior$covariance_strength,
    fit$posterior$covariance_strength
  )
})


test_that("rba_robustness records marginal posterior representation", {
  fit <- make_robustness_fit()

  robustness <- rba_robustness(
    fit
  )

  expect_identical(
    robustness$metadata$n_assets,
    length(fit$posterior$mean)
  )

  expect_identical(
    robustness$metadata$representation,
    "marginal"
  )

  expect_identical(
    robustness$metadata$distribution,
    "normal_inverse_wishart"
  )
})


test_that("rba_robustness preserves asset names and order", {
  fit <- make_robustness_fit()

  asset_names <- names(
    fit$posterior$mean
  )

  robustness <- rba_robustness(
    fit
  )

  expect_identical(
    names(robustness$mean$center),
    asset_names
  )

  expect_identical(
    rownames(robustness$mean$dispersion),
    asset_names
  )

  expect_identical(
    colnames(robustness$mean$dispersion),
    asset_names
  )

  expect_identical(
    rownames(robustness$covariance$center),
    asset_names
  )

  expect_identical(
    colnames(robustness$covariance$center),
    asset_names
  )
})

test_that("rba_robustness mean center is posterior mean", {
  fit <- make_robustness_fit()

  robustness <- rba_robustness(
    fit
  )

  expect_identical(
    robustness$mean$center,
    fit$posterior$mean
  )
})


test_that("rba_robustness covariance center is inverse-Wishart mode", {
  fit <- make_robustness_fit()

  robustness <- rba_robustness(
    fit
  )

  n_assets <- length(
    fit$posterior$mean
  )

  covariance_strength <-
    fit$posterior$covariance_strength

  expected_center <-
    covariance_strength /
    (
      covariance_strength +
        n_assets +
        1
    ) *
    fit$posterior$covariance

  expect_equal(
    robustness$covariance$center,
    expected_center,
    tolerance = 1e-14
  )
})


test_that("rba_robustness produces positive-definite centers and dispersions", {
  fit <- make_robustness_fit()

  robustness <- rba_robustness(
    fit
  )

  expect_silent(
    chol(robustness$mean$dispersion)
  )

  expect_silent(
    chol(robustness$covariance$center)
  )

  expect_silent(
    chol(robustness$covariance$dispersion)
  )
})

test_that("rba_robustness validates fit", {
  expect_error(
    rba_robustness(
      matrix(1, 2L, 2L)
    ),
    "rba_fit"
  )
})


test_that("rba_robustness validates mean level", {
  fit <- make_robustness_fit()

  expect_error(
    rba_robustness(
      fit,
      mean_level = 0
    ),
    "strictly between 0 and 1"
  )

  expect_error(
    rba_robustness(
      fit,
      mean_level = 1
    ),
    "strictly between 0 and 1"
  )
})


test_that("rba_robustness validates covariance level", {
  fit <- make_robustness_fit()

  expect_error(
    rba_robustness(
      fit,
      covariance_level = 0
    ),
    "strictly between 0 and 1"
  )

  expect_error(
    rba_robustness(
      fit,
      covariance_level = 1
    ),
    "strictly between 0 and 1"
  )
})


test_that("rba_robustness does not modify fit", {
  fit <- make_robustness_fit()
  fit_before <- fit

  rba_robustness(
    fit,
    mean_level = 0.10,
    covariance_level = 0.10
  )

  expect_identical(
    fit,
    fit_before
  )
})

test_that("rba_robustness requires marginal covariance of mean", {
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

  fit <- rba_fit(
    returns = returns,
    prior = prior
  )

  n_assets <- length(
    fit$posterior$mean
  )

  expect_gt(
    fit$posterior$covariance_strength,
    n_assets - 1
  )

  expect_lte(
    fit$posterior$covariance_strength,
    n_assets + 1
  )

  expect_silent(
    compute_covariance_uncertainty(
      reference_covariance = fit$posterior$covariance,
      covariance_strength = fit$posterior$covariance_strength,
      level = 0.10
    )
  )

  expect_error(
    rba_robustness(
      fit
    ),
    "does not exist"
  )
})


test_that("print.rba_robustness returns object invisibly", {
  fit <- make_robustness_fit()

  robustness <- rba_robustness(
    fit
  )

  returned <- NULL

  output <- cli::cli_fmt({
    returned <- print(robustness)
  })

  expect_identical(
    returned,
    robustness
  )

  expect_true(
    length(output) > 0L
  )
})


test_that("print.rba_robustness identifies object and representation", {
  fit <- make_robustness_fit()

  robustness <- rba_robustness(
    fit
  )

  output <- cli::cli_fmt({
    print(robustness)
  })

  expect_true(
    any(
      grepl(
        "rba_robustness",
        output,
        fixed = TRUE
      )
    )
  )

  expect_true(
    any(
      grepl(
        "Representation:",
        output,
        fixed = TRUE
      ) &
        grepl(
          "marginal",
          output,
          fixed = TRUE
        )
    )
  )
})


test_that("print.rba_robustness reports number of assets", {
  fit <- make_robustness_fit()

  robustness <- rba_robustness(
    fit
  )

  output <- cli::cli_fmt({
    print(robustness)
  })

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


test_that("print.rba_robustness reports mean uncertainty", {
  fit <- make_robustness_fit()

  robustness <- rba_robustness(
    fit,
    mean_level = 0.15
  )

  output <- cli::cli_fmt({
    print(robustness)
  })

  expect_true(
    any(
      grepl(
        "Mean uncertainty",
        output,
        fixed = TRUE
      )
    )
  )

  expect_true(
    any(
      grepl(
        "Posterior mass:",
        output,
        fixed = TRUE
      ) &
        grepl(
          "15.0%",
          output,
          fixed = TRUE
        )
    )
  )

  expect_true(
    any(
      grepl(
        "exact multivariate Student t",
        output,
        fixed = TRUE
      )
    )
  )
})


test_that("print.rba_robustness reports covariance uncertainty", {
  fit <- make_robustness_fit()

  robustness <- rba_robustness(
    fit,
    covariance_level = 0.25
  )

  output <- cli::cli_fmt({
    print(robustness)
  })

  expect_true(
    any(
      grepl(
        "Covariance uncertainty",
        output,
        fixed = TRUE
      )
    )
  )

  expect_true(
    any(
      grepl(
        "Nominal posterior mass:",
        output,
        fixed = TRUE
      ) &
        grepl(
          "25.0%",
          output,
          fixed = TRUE
        )
    )
  )

  expect_true(
    any(
      grepl(
        "chi-square approximation",
        output,
        fixed = TRUE
      )
    )
  )
})


test_that("print.rba_robustness reports uncertainty dimensions", {
  fit <- make_robustness_fit()

  robustness <- rba_robustness(
    fit
  )

  output <- cli::cli_fmt({
    print(robustness)
  })

  expect_true(
    any(
      grepl(
        "Dimension:",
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

  expect_true(
    any(
      grepl(
        "6 (vech)",
        output,
        fixed = TRUE
      )
    )
  )
})


test_that("print.rba_robustness reports uncertainty centers", {
  fit <- make_robustness_fit()

  robustness <- rba_robustness(
    fit
  )

  output <- cli::cli_fmt({
    print(robustness)
  })

  expect_true(
    any(
      grepl(
        "posterior mean",
        output,
        fixed = TRUE
      )
    )
  )

  expect_true(
    any(
      grepl(
        "inverse-Wishart mode",
        output,
        fixed = TRUE
      )
    )
  )
})


test_that("print.rba_robustness remains compact", {
  fit <- make_robustness_fit()

  robustness <- rba_robustness(
    fit
  )

  output <- cli::cli_fmt({
    print(robustness)
  })

  expect_lt(
    length(output),
    25L
  )
})


test_that("summary.rba_robustness returns expected class", {
  fit <- make_robustness_fit()

  robustness <- rba_robustness(
    fit
  )

  result <- summary(
    robustness
  )

  expect_s3_class(
    result,
    "summary_rba_robustness"
  )

  expect_named(
    result,
    c(
      "posterior",
      "mean",
      "covariance",
      "metadata"
    )
  )
})


test_that("summary.rba_robustness stores posterior strengths", {
  fit <- make_robustness_fit()

  robustness <- rba_robustness(
    fit
  )

  result <- summary(
    robustness
  )

  expect_identical(
    result$posterior$mean_strength,
    fit$posterior$mean_strength
  )

  expect_identical(
    result$posterior$covariance_strength,
    fit$posterior$covariance_strength
  )
})


test_that("summary.rba_robustness stores mean uncertainty geometry", {
  fit <- make_robustness_fit()

  robustness <- rba_robustness(
    fit,
    mean_level = 0.15
  )

  result <- summary(
    robustness
  )

  expect_identical(
    result$mean$level,
    robustness$mean$level
  )

  expect_identical(
    result$mean$radius,
    robustness$mean$radius
  )

  expect_identical(
    result$mean$radius_squared,
    robustness$mean$radius_squared
  )

  expect_identical(
    result$mean$dimension,
    robustness$mean$dimension
  )

  expect_identical(
    result$mean$degrees_of_freedom,
    robustness$mean$degrees_of_freedom
  )

  expect_identical(
    result$mean$calibration,
    "multivariate_t_exact"
  )
})


test_that("summary.rba_robustness stores covariance uncertainty geometry", {
  fit <- make_robustness_fit()

  robustness <- rba_robustness(
    fit,
    covariance_level = 0.25
  )

  result <- summary(
    robustness
  )

  expect_identical(
    result$covariance$level,
    robustness$covariance$level
  )

  expect_identical(
    result$covariance$radius,
    robustness$covariance$radius
  )

  expect_identical(
    result$covariance$radius_squared,
    robustness$covariance$radius_squared
  )

  expect_identical(
    result$covariance$dimension,
    robustness$covariance$dimension
  )

  expect_identical(
    result$covariance$parameterization,
    "vech"
  )

  expect_identical(
    result$covariance$calibration,
    "chi_square_approximation"
  )
})


test_that("summary.rba_robustness does not copy geometry matrices", {
  fit <- make_robustness_fit()

  robustness <- rba_robustness(
    fit
  )

  result <- summary(
    robustness
  )

  expect_false(
    is.matrix(result$mean$center)
  )

  expect_false(
    is.matrix(result$mean$dispersion)
  )

  expect_false(
    is.matrix(result$covariance$center)
  )

  expect_false(
    is.matrix(result$covariance$dispersion)
  )
})


test_that("print.summary_rba_robustness reports posterior information", {
  fit <- make_robustness_fit()

  robustness <- rba_robustness(
    fit
  )

  result <- summary(
    robustness
  )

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


test_that("print.summary_rba_robustness reports mean uncertainty details", {
  fit <- make_robustness_fit()

  robustness <- rba_robustness(
    fit,
    mean_level = 0.15
  )

  result <- summary(
    robustness
  )

  output <- cli::cli_fmt({
    print(result)
  })

  expect_true(
    any(
      grepl(
        "Mean uncertainty",
        output,
        fixed = TRUE
      )
    )
  )

  expect_true(
    any(
      grepl(
        "15.0%",
        output,
        fixed = TRUE
      )
    )
  )

  expect_true(
    any(
      grepl(
        "Student t df:",
        output,
        fixed = TRUE
      )
    )
  )

  expect_true(
    any(
      grepl(
        "Radius:",
        output,
        fixed = TRUE
      )
    )
  )

  expect_true(
    any(
      grepl(
        "exact multivariate Student t",
        output,
        fixed = TRUE
      )
    )
  )
})


test_that("print.summary_rba_robustness reports covariance uncertainty details", {
  fit <- make_robustness_fit()

  robustness <- rba_robustness(
    fit,
    covariance_level = 0.25
  )

  result <- summary(
    robustness
  )

  output <- cli::cli_fmt({
    print(result)
  })

  expect_true(
    any(
      grepl(
        "Covariance uncertainty",
        output,
        fixed = TRUE
      )
    )
  )

  expect_true(
    any(
      grepl(
        "25.0%",
        output,
        fixed = TRUE
      )
    )
  )

  expect_true(
    any(
      grepl(
        "Parameterization:",
        output,
        fixed = TRUE
      ) &
        grepl(
          "vech",
          output,
          fixed = TRUE
        )
    )
  )

  expect_true(
    any(
      grepl(
        "chi-square approximation",
        output,
        fixed = TRUE
      )
    )
  )
})


test_that("print.summary_rba_robustness distinguishes nominal covariance mass", {
  fit <- make_robustness_fit()

  robustness <- rba_robustness(
    fit
  )

  result <- summary(
    robustness
  )

  output <- cli::cli_fmt({
    print(result)
  })

  output_text <- paste(
    output,
    collapse = " "
  )

  expect_true(
    grepl(
      "Nominal posterior mass",
      output_text,
      fixed = TRUE
    )
  )

  expect_true(
    grepl(
      "nominal",
      output_text,
      ignore.case = TRUE
    )
  )

  expect_true(
    grepl(
      "approximate",
      output_text,
      ignore.case = TRUE
    )
  )
})


test_that("print.summary_rba_robustness returns object invisibly", {
  fit <- make_robustness_fit()

  robustness <- rba_robustness(
    fit
  )

  result <- summary(
    robustness
  )

  returned <- NULL

  output <- cli::cli_fmt({
    returned <- print(result)
  })

  expect_identical(
    returned,
    result
  )

  expect_true(
    length(output) > 0L
  )
})


test_that("summary.rba_robustness does not modify robustness object", {
  fit <- make_robustness_fit()

  robustness <- rba_robustness(
    fit
  )

  robustness_before <- robustness

  result <- summary(
    robustness
  )

  cli::cli_fmt({
    print(result)
  })

  expect_identical(
    robustness,
    robustness_before
  )
})
