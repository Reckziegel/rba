make_worst_case_fit <- function() {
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

  prior_covariance <- diag(2)

  dimnames(prior_covariance) <- list(
    asset_names,
    asset_names
  )

  prior <- rba_prior(
    mean = stats::setNames(
      c(0.25, -0.10),
      asset_names
    ),
    covariance = prior_covariance,
    mean_weight = 0.50,
    covariance_weight = 0.50
  )

  rba_fit(
    returns = returns,
    prior = prior
  )
}


make_worst_case_robustness <- function() {
  make_worst_case_fit() |>
    rba_robustness(
      mean_level = 0.10,
      covariance_level = 0.10
    )
}


test_that("worst-case weights must be numeric", {
  robustness <- make_worst_case_robustness()

  expect_error(
    validate_worst_case_weights(
      robustness,
      c("0.5", "0.5")
    ),
    "`weights` must be a numeric vector"
  )
})


test_that("worst-case weights must be a vector", {
  robustness <- make_worst_case_robustness()

  expect_error(
    validate_worst_case_weights(
      robustness,
      matrix(
        c(0.5, 0.5),
        ncol = 1
      )
    ),
    "`weights` must be a numeric vector"
  )
})


test_that("worst-case weights must have the correct length", {
  robustness <- make_worst_case_robustness()

  expect_error(
    validate_worst_case_weights(
      robustness,
      c(0.2, 0.3, 0.5)
    ),
    "must have length 2"
  )
})


test_that("worst-case weights must be finite", {
  robustness <- make_worst_case_robustness()

  expect_error(
    validate_worst_case_weights(
      robustness,
      c(0.5, NA_real_)
    ),
    "only finite values"
  )

  expect_error(
    validate_worst_case_weights(
      robustness,
      c(0.5, Inf)
    ),
    "only finite values"
  )
})


test_that("unnamed worst-case weights inherit asset names", {
  robustness <- make_worst_case_robustness()

  weights <- validate_worst_case_weights(
    robustness,
    c(0.4, 0.6)
  )

  expect_identical(
    names(weights),
    c(
      "asset_a",
      "asset_b"
    )
  )

  expect_equal(
    unname(weights),
    c(0.4, 0.6)
  )
})


test_that("named worst-case weights preserve the exact asset order", {
  robustness <- make_worst_case_robustness()

  weights <- c(
    asset_a = 0.4,
    asset_b = 0.6
  )

  validated <- validate_worst_case_weights(
    robustness,
    weights
  )

  expect_identical(
    validated,
    weights
  )
})


test_that("worst-case weights are never silently reordered", {
  robustness <- make_worst_case_robustness()

  weights <- c(
    asset_b = 0.6,
    asset_a = 0.4
  )

  expect_error(
    validate_worst_case_weights(
      robustness,
      weights
    ),
    "must match the asset names exactly"
  )
})


test_that("quadratic_form computes x' A x", {
  x <- c(2, -1)

  matrix <- matrix(
    c(
      4, 1,
      1, 3
    ),
    nrow = 2,
    byrow = TRUE
  )

  expect_equal(
    quadratic_form(
      x,
      matrix
    ),
    15
  )
})


test_that("mean worst case matches the ellipsoidal closed form", {
  robustness <- make_worst_case_robustness()

  weights <- validate_worst_case_weights(
    robustness,
    c(
      asset_a = 0.35,
      asset_b = 0.65
    )
  )

  result <- compute_worst_case_mean(
    robustness,
    weights
  )

  center <- robustness$mean$center
  dispersion <- robustness$mean$dispersion
  radius <- robustness$mean$radius

  directional_dispersion <- quadratic_form(
    weights,
    dispersion
  )

  expected_center_value <- sum(
    weights * center
  )

  expected_penalty <- radius *
    sqrt(directional_dispersion)

  expected_parameter <- center -
    radius *
    drop(dispersion %*% weights) /
    sqrt(directional_dispersion)

  names(expected_parameter) <- names(center)

  expect_equal(
    result$center_value,
    expected_center_value
  )

  expect_equal(
    result$penalty,
    expected_penalty
  )

  expect_equal(
    result$worst_case_value,
    expected_center_value - expected_penalty
  )

  expect_equal(
    result$worst_case_parameter,
    expected_parameter
  )

  expect_true(
    result$optimizer_unique
  )
})


test_that("mean worst-case parameter lies on the ellipsoid boundary", {
  robustness <- make_worst_case_robustness()

  weights <- validate_worst_case_weights(
    robustness,
    c(
      asset_a = 0.25,
      asset_b = 0.75
    )
  )

  result <- compute_worst_case_mean(
    robustness,
    weights
  )

  center <- robustness$mean$center
  dispersion <- robustness$mean$dispersion
  radius_squared <- robustness$mean$radius_squared

  difference <- result$worst_case_parameter - center

  chol_dispersion <- chol(
    dispersion
  )

  standardized_difference <- forwardsolve(
    t(chol_dispersion),
    difference
  )

  mahalanobis_squared <- sum(
    standardized_difference^2
  )

  expect_equal(
    mahalanobis_squared,
    radius_squared,
    tolerance = 1e-12
  )
})


test_that("mean worst-case value is no greater than the center value", {
  robustness <- make_worst_case_robustness()

  weights <- validate_worst_case_weights(
    robustness,
    c(
      asset_a = -0.40,
      asset_b = 1.30
    )
  )

  result <- compute_worst_case_mean(
    robustness,
    weights
  )

  expect_lte(
    result$worst_case_value,
    result$center_value
  )
})


test_that("mean worst case agrees with the NIW closed form", {
  fit <- make_worst_case_fit()

  robustness <- rba_robustness(
    fit,
    mean_level = 0.10,
    covariance_level = 0.10
  )

  weights <- validate_worst_case_weights(
    robustness,
    c(
      asset_a = 0.30,
      asset_b = 0.70
    )
  )

  result <- compute_worst_case_mean(
    robustness,
    weights
  )

  n_assets <- robustness$metadata$n_assets

  mean_strength <- fit$posterior$mean_strength
  covariance_strength <- fit$posterior$covariance_strength
  sigma_1 <- fit$posterior$covariance

  gamma_mu <- robustness$mean$radius *
    sqrt(
      covariance_strength /
        (
          mean_strength *
            (
              covariance_strength -
                n_assets -
                1
            )
        )
    )

  expected_value <- sum(
    weights * fit$posterior$mean
  ) -
    gamma_mu *
    sqrt(
      quadratic_form(
        weights,
        sigma_1
      )
    )

  expect_equal(
    result$worst_case_value,
    expected_value,
    tolerance = 1e-12
  )
})


test_that("mean worst-case parameter is invariant to positive scaling", {
  robustness <- make_worst_case_robustness()

  weights <- validate_worst_case_weights(
    robustness,
    c(
      asset_a = 0.30,
      asset_b = 0.70
    )
  )

  scaled_weights <- validate_worst_case_weights(
    robustness,
    4 * weights
  )

  result <- compute_worst_case_mean(
    robustness,
    weights
  )

  scaled_result <- compute_worst_case_mean(
    robustness,
    scaled_weights
  )

  expect_equal(
    scaled_result$worst_case_parameter,
    result$worst_case_parameter,
    tolerance = 1e-12
  )

  expect_equal(
    scaled_result$worst_case_value,
    4 * result$worst_case_value,
    tolerance = 1e-12
  )
})


test_that("negative scaling selects the opposite mean boundary point", {
  robustness <- make_worst_case_robustness()

  weights <- validate_worst_case_weights(
    robustness,
    c(
      asset_a = 0.30,
      asset_b = 0.70
    )
  )

  result <- compute_worst_case_mean(
    robustness,
    weights
  )

  negative_result <- compute_worst_case_mean(
    robustness,
    -weights
  )

  center <- robustness$mean$center

  expect_equal(
    negative_result$worst_case_parameter,
    2 * center - result$worst_case_parameter,
    tolerance = 1e-12
  )
})


test_that("zero weights return the center as canonical optimizer", {
  robustness <- make_worst_case_robustness()

  weights <- validate_worst_case_weights(
    robustness,
    c(0, 0)
  )

  result <- compute_worst_case_mean(
    robustness,
    weights
  )

  expect_equal(
    result$center_value,
    0
  )

  expect_equal(
    result$penalty,
    0
  )

  expect_equal(
    result$worst_case_value,
    0
  )

  expect_identical(
    result$worst_case_parameter,
    robustness$mean$center
  )

  expect_false(
    result$optimizer_unique
  )
})


test_that("mean worst-case computation does not mutate its inputs", {
  robustness <- make_worst_case_robustness()

  weights <- validate_worst_case_weights(
    robustness,
    c(
      asset_a = 0.40,
      asset_b = 0.60
    )
  )

  robustness_before <- robustness
  weights_before <- weights

  compute_worst_case_mean(
    robustness,
    weights
  )

  expect_identical(
    robustness,
    robustness_before
  )

  expect_identical(
    weights,
    weights_before
  )
})

test_that("covariance worst case matches the closed-form solution", {
  robustness <- make_worst_case_robustness()

  weights <- validate_worst_case_weights(
    robustness,
    c(
      asset_a = 0.35,
      asset_b = 0.65
    )
  )

  result <- compute_worst_case_covariance(
    robustness,
    weights
  )

  center <- robustness$covariance$center
  radius <- robustness$covariance$radius
  n_assets <- robustness$metadata$n_assets

  covariance_strength <- robustness$posterior$covariance_strength

  relative_penalty <- radius *
    sqrt(
      2 /
        (
          covariance_strength +
            n_assets +
            1
        )
    )

  expected_center_value <- quadratic_form(
    weights,
    center
  )

  center_direction <- drop(
    center %*% weights
  )

  expected_parameter <- center +
    relative_penalty *
    tcrossprod(center_direction) /
    expected_center_value

  dimnames(expected_parameter) <- dimnames(center)

  expected_penalty <- relative_penalty *
    expected_center_value

  expect_equal(
    result$center_value,
    expected_center_value,
    tolerance = 1e-12
  )

  expect_equal(
    result$penalty,
    expected_penalty,
    tolerance = 1e-12
  )

  expect_equal(
    result$worst_case_value,
    expected_center_value + expected_penalty,
    tolerance = 1e-12
  )

  expect_equal(
    result$worst_case_parameter,
    expected_parameter,
    tolerance = 1e-12
  )

  expect_true(
    result$optimizer_unique
  )
})


test_that("covariance worst-case parameter is symmetric", {
  robustness <- make_worst_case_robustness()

  weights <- validate_worst_case_weights(
    robustness,
    c(
      asset_a = -0.40,
      asset_b = 1.30
    )
  )

  result <- compute_worst_case_covariance(
    robustness,
    weights
  )

  expect_equal(
    result$worst_case_parameter,
    t(result$worst_case_parameter),
    tolerance = 1e-14
  )
})


test_that("covariance worst-case parameter is positive definite", {
  robustness <- make_worst_case_robustness()

  weights <- validate_worst_case_weights(
    robustness,
    c(
      asset_a = -0.40,
      asset_b = 1.30
    )
  )

  result <- compute_worst_case_covariance(
    robustness,
    weights
  )

  expect_silent(
    chol(result$worst_case_parameter)
  )
})


test_that("covariance worst-case parameter lies on ellipsoid boundary", {
  robustness <- make_worst_case_robustness()

  weights <- validate_worst_case_weights(
    robustness,
    c(
      asset_a = 0.25,
      asset_b = 0.75
    )
  )

  result <- compute_worst_case_covariance(
    robustness,
    weights
  )

  center <- robustness$covariance$center
  dispersion <- robustness$covariance$dispersion
  radius_squared <- robustness$covariance$radius_squared

  difference <- vech_matrix(
    result$worst_case_parameter -
      center
  )

  chol_dispersion <- chol(
    dispersion
  )

  standardized_difference <- forwardsolve(
    t(chol_dispersion),
    difference
  )

  mahalanobis_squared <- sum(
    standardized_difference^2
  )

  expect_equal(
    mahalanobis_squared,
    radius_squared,
    tolerance = 1e-12
  )
})


test_that("covariance worst-case objective matches returned parameter", {
  robustness <- make_worst_case_robustness()

  weights <- validate_worst_case_weights(
    robustness,
    c(
      asset_a = 0.20,
      asset_b = 0.80
    )
  )

  result <- compute_worst_case_covariance(
    robustness,
    weights
  )

  parameter_value <- quadratic_form(
    weights,
    result$worst_case_parameter
  )

  expect_equal(
    parameter_value,
    result$worst_case_value,
    tolerance = 1e-12
  )
})


test_that("covariance worst-case value is no smaller than center value", {
  robustness <- make_worst_case_robustness()

  weights <- validate_worst_case_weights(
    robustness,
    c(
      asset_a = -0.50,
      asset_b = 1.50
    )
  )

  result <- compute_worst_case_covariance(
    robustness,
    weights
  )

  expect_gte(
    result$worst_case_value,
    result$center_value
  )

  expect_gte(
    result$penalty,
    0
  )
})


test_that("covariance worst case agrees with NIW closed form", {
  fit <- make_worst_case_fit()

  robustness <- rba_robustness(
    fit,
    mean_level = 0.10,
    covariance_level = 0.10
  )

  weights <- validate_worst_case_weights(
    robustness,
    c(
      asset_a = 0.30,
      asset_b = 0.70
    )
  )

  result <- compute_worst_case_covariance(
    robustness,
    weights
  )

  n_assets <- robustness$metadata$n_assets
  radius <- robustness$covariance$radius

  covariance_strength <- fit$posterior$covariance_strength
  sigma_1 <- fit$posterior$covariance

  a_sigma <- covariance_strength /
    (
      covariance_strength +
        n_assets +
        1
    )

  m_sigma <- 2 * covariance_strength^2 /
    (
      covariance_strength +
        n_assets +
        1
    )^3

  sigma_1_value <- quadratic_form(
    weights,
    sigma_1
  )

  gamma_sigma <- a_sigma +
    radius * sqrt(m_sigma)

  expected_value <- gamma_sigma *
    sigma_1_value

  sigma_1_direction <- drop(
    sigma_1 %*% weights
  )

  expected_parameter <- a_sigma *
    sigma_1 +
    radius *
    sqrt(m_sigma) *
    tcrossprod(sigma_1_direction) /
    sigma_1_value

  dimnames(expected_parameter) <- dimnames(sigma_1)

  expect_equal(
    result$worst_case_value,
    expected_value,
    tolerance = 1e-12
  )

  expect_equal(
    result$worst_case_parameter,
    expected_parameter,
    tolerance = 1e-12
  )
})


test_that("covariance worst-case parameter is invariant to weight scaling", {
  robustness <- make_worst_case_robustness()

  weights <- validate_worst_case_weights(
    robustness,
    c(
      asset_a = 0.30,
      asset_b = 0.70
    )
  )

  result <- compute_worst_case_covariance(
    robustness,
    weights
  )

  positive_scaled <- compute_worst_case_covariance(
    robustness,
    4 * weights
  )

  negative_scaled <- compute_worst_case_covariance(
    robustness,
    -3 * weights
  )

  expect_equal(
    positive_scaled$worst_case_parameter,
    result$worst_case_parameter,
    tolerance = 1e-12
  )

  expect_equal(
    negative_scaled$worst_case_parameter,
    result$worst_case_parameter,
    tolerance = 1e-12
  )

  expect_equal(
    positive_scaled$worst_case_value,
    16 * result$worst_case_value,
    tolerance = 1e-12
  )

  expect_equal(
    negative_scaled$worst_case_value,
    9 * result$worst_case_value,
    tolerance = 1e-12
  )

  expect_equal(
    positive_scaled$penalty,
    16 * result$penalty,
    tolerance = 1e-12
  )

  expect_equal(
    negative_scaled$penalty,
    9 * result$penalty,
    tolerance = 1e-12
  )
})


test_that("zero weights return covariance center as canonical optimizer", {
  robustness <- make_worst_case_robustness()

  weights <- validate_worst_case_weights(
    robustness,
    c(0, 0)
  )

  result <- compute_worst_case_covariance(
    robustness,
    weights
  )

  expect_equal(
    result$center_value,
    0
  )

  expect_equal(
    result$penalty,
    0
  )

  expect_equal(
    result$worst_case_value,
    0
  )

  expect_identical(
    result$worst_case_parameter,
    robustness$covariance$center
  )

  expect_false(
    result$optimizer_unique
  )
})


test_that("covariance worst case preserves matrix dimnames", {
  robustness <- make_worst_case_robustness()

  weights <- validate_worst_case_weights(
    robustness,
    c(
      asset_a = 0.40,
      asset_b = 0.60
    )
  )

  result <- compute_worst_case_covariance(
    robustness,
    weights
  )

  expect_identical(
    dimnames(result$worst_case_parameter),
    dimnames(robustness$covariance$center)
  )
})


test_that("covariance worst-case computation does not mutate inputs", {
  robustness <- make_worst_case_robustness()

  weights <- validate_worst_case_weights(
    robustness,
    c(
      asset_a = 0.40,
      asset_b = 0.60
    )
  )

  robustness_before <- robustness
  weights_before <- weights

  compute_worst_case_covariance(
    robustness,
    weights
  )

  expect_identical(
    robustness,
    robustness_before
  )

  expect_identical(
    weights,
    weights_before
  )
})

oracle_ellipsoid_point_2d <- function(
    center,
    dispersion,
    radius,
    angle
) {
  lower_cholesky <- t(chol(dispersion))

  direction <- c(
    cos(angle),
    sin(angle)
  )

  center +
    radius *
    drop(lower_cholesky %*% direction)
}


oracle_worst_case_mean <- function(
    robustness,
    weights
) {
  center <- robustness$mean$center
  dispersion <- robustness$mean$dispersion
  radius <- robustness$mean$radius

  if (all(weights == 0)) {
    return(
      list(
        value = 0,
        parameter = center
      )
    )
  }

  objective <- function(angle) {
    candidate <- oracle_ellipsoid_point_2d(
      center = center,
      dispersion = dispersion,
      radius = radius,
      angle = angle
    )

    sum(weights * candidate)
  }

  optimum <- stats::optimize(
    f = objective,
    interval = c(0, 2 * pi),
    maximum = FALSE,
    tol = sqrt(.Machine$double.eps)
  )

  parameter <- oracle_ellipsoid_point_2d(
    center = center,
    dispersion = dispersion,
    radius = radius,
    angle = optimum$minimum
  )

  names(parameter) <- names(center)

  list(
    value = optimum$objective,
    parameter = parameter
  )
}


oracle_sphere_direction_3d <- function(theta, phi) {
  c(
    sin(theta) * cos(phi),
    sin(theta) * sin(phi),
    cos(theta)
  )
}


oracle_ellipsoid_point_3d <- function(
    center,
    dispersion,
    radius,
    theta,
    phi
) {
  lower_cholesky <- t(chol(dispersion))

  direction <- oracle_sphere_direction_3d(
    theta = theta,
    phi = phi
  )

  center +
    radius *
    drop(lower_cholesky %*% direction)
}


oracle_unvech_2d <- function(x, asset_names = NULL) {
  matrix <- matrix(
    c(
      x[[1]], x[[2]],
      x[[2]], x[[3]]
    ),
    nrow = 2,
    byrow = TRUE
  )

  if (!is.null(asset_names)) {
    dimnames(matrix) <- list(
      asset_names,
      asset_names
    )
  }

  matrix
}


oracle_worst_case_covariance <- function(
    robustness,
    weights
) {
  center_matrix <- robustness$covariance$center

  asset_names <- rownames(
    center_matrix
  )

  center <- c(
    center_matrix[1, 1],
    center_matrix[2, 1],
    center_matrix[2, 2]
  )

  dispersion <- robustness$covariance$dispersion
  radius <- robustness$covariance$radius

  if (all(weights == 0)) {
    return(
      list(
        value = 0,
        parameter = center_matrix
      )
    )
  }

  objective <- function(par) {
    candidate_vech <- oracle_ellipsoid_point_3d(
      center = center,
      dispersion = dispersion,
      radius = radius,
      theta = par[[1]],
      phi = par[[2]]
    )

    candidate <- oracle_unvech_2d(
      candidate_vech,
      asset_names = asset_names
    )

    - quadratic_form(weights, candidate)
  }

  starting_points <- expand.grid(
    theta = c(
      pi / 6,
      pi / 3,
      pi / 2,
      2 * pi / 3,
      5 * pi / 6
    ),
    phi = seq(
      0,
      3 * pi / 2,
      length.out = 4
    )
  )

  solutions <- lapply(
    seq_len(nrow(starting_points)),
    function(index) {
      start <- unlist(
        starting_points[index, ],
        use.names = FALSE
      )

      stats::optim(
        par = start,
        fn = objective,
        method = "L-BFGS-B",
        lower = c(0, 0),
        upper = c(pi, 2 * pi),
        control = list(
          factr = 1e7,
          pgtol = 1e-10
        )
      )
    }
  )

  objective_values <- vapply(
    solutions,
    function(solution) solution$value,
    numeric(1)
  )

  best <- solutions[[which.min(objective_values)]]

  parameter_vech <- oracle_ellipsoid_point_3d(
    center = center,
    dispersion = dispersion,
    radius = radius,
    theta = best$par[[1]],
    phi = best$par[[2]]
  )

  parameter <- oracle_unvech_2d(
    parameter_vech,
    asset_names = asset_names
  )

  list(
    value = -best$value,
    parameter = parameter
  )
}

test_that("mean closed form agrees with independent numerical oracle", {
  robustness <- make_worst_case_robustness()

  weights <- validate_worst_case_weights(
    robustness,
    c(
      asset_a = -0.35,
      asset_b = 1.20
    )
  )

  closed_form <- compute_worst_case_mean(
    robustness,
    weights
  )

  oracle <- oracle_worst_case_mean(
    robustness,
    weights
  )

  expect_equal(
    closed_form$worst_case_value,
    oracle$value,
    tolerance = 1e-8
  )

  expect_equal(
    closed_form$worst_case_parameter,
    oracle$parameter,
    tolerance = 1e-7
  )
})


test_that("mean numerical oracle also agrees for negative scaling", {
  robustness <- make_worst_case_robustness()

  weights <- validate_worst_case_weights(
    robustness,
    c(
      asset_a = 0.30,
      asset_b = 0.70
    )
  )

  weights <- -2.5 * weights

  closed_form <- compute_worst_case_mean(
    robustness,
    weights
  )

  oracle <- oracle_worst_case_mean(
    robustness,
    weights
  )

  expect_equal(
    closed_form$worst_case_value,
    oracle$value,
    tolerance = 1e-8
  )

  expect_equal(
    closed_form$worst_case_parameter,
    oracle$parameter,
    tolerance = 1e-7
  )
})


test_that("covariance closed form agrees with independent numerical oracle", {
  robustness <- make_worst_case_robustness()

  weights <- validate_worst_case_weights(
    robustness,
    c(
      asset_a = -0.40,
      asset_b = 1.30
    )
  )

  closed_form <- compute_worst_case_covariance(
    robustness,
    weights
  )

  oracle <- oracle_worst_case_covariance(
    robustness,
    weights
  )

  expect_equal(
    closed_form$worst_case_value,
    oracle$value,
    tolerance = 1e-7
  )

  expect_equal(
    closed_form$worst_case_parameter,
    oracle$parameter,
    tolerance = 1e-6
  )
})


test_that("covariance numerical oracle agrees under negative scaling", {
  robustness <- make_worst_case_robustness()

  weights <- validate_worst_case_weights(
    robustness,
    c(
      asset_a = 0.25,
      asset_b = 0.75
    )
  )

  weights <- -3 * weights

  closed_form <- compute_worst_case_covariance(
    robustness,
    weights
  )

  oracle <- oracle_worst_case_covariance(
    robustness,
    weights
  )

  expect_equal(
    closed_form$worst_case_value,
    oracle$value,
    tolerance = 1e-7
  )

  expect_equal(
    closed_form$worst_case_parameter,
    oracle$parameter,
    tolerance = 1e-6
  )
})


test_that("numerical covariance oracle reaches the ellipsoid boundary", {
  robustness <- make_worst_case_robustness()

  weights <- validate_worst_case_weights(
    robustness,
    c(
      asset_a = -0.20,
      asset_b = 1.10
    )
  )

  oracle <- oracle_worst_case_covariance(
    robustness,
    weights
  )

  center <- robustness$covariance$center
  dispersion <- robustness$covariance$dispersion

  difference <- c(
    oracle$parameter[1, 1] - center[1, 1],
    oracle$parameter[2, 1] - center[2, 1],
    oracle$parameter[2, 2] - center[2, 2]
  )

  lower_cholesky <- t(
    chol(dispersion)
  )

  standardized <- forwardsolve(
    lower_cholesky,
    difference
  )

  distance_squared <- sum(
    standardized^2
  )

  expect_equal(
    distance_squared,
    robustness$covariance$radius_squared,
    tolerance = 1e-8
  )
})


test_that("numerical covariance oracle selects a positive definite optimum", {
  robustness <- make_worst_case_robustness()

  weights <- validate_worst_case_weights(
    robustness,
    c(
      asset_a = -0.45,
      asset_b = 1.35
    )
  )

  oracle <- oracle_worst_case_covariance(
    robustness,
    weights
  )

  expect_silent(
    chol(oracle$parameter)
  )
})

vech_permutation_indices <- function(
    n_assets,
    permutation
) {
  index_matrix <- matrix(
    0L,
    nrow = n_assets,
    ncol = n_assets
  )

  lower_indices <- which(
    lower.tri(
      index_matrix,
      diag = TRUE
    ),
    arr.ind = TRUE
  )

  for (index in seq_len(nrow(lower_indices))) {
    row <- lower_indices[index, 1]
    column <- lower_indices[index, 2]

    index_matrix[row, column] <- index
    index_matrix[column, row] <- index
  }

  as.integer(
    vech_matrix(
      index_matrix[
        permutation,
        permutation,
        drop = FALSE
      ]
    )
  )
}


permute_worst_case_robustness <- function(
    robustness,
    permutation
) {
  permuted <- robustness

  vech_permutation <- vech_permutation_indices(
    n_assets = robustness$metadata$n_assets,
    permutation = permutation
  )

  permuted$mean$center <- robustness$mean$center[
    permutation
  ]

  permuted$mean$dispersion <- robustness$mean$dispersion[
    permutation,
    permutation,
    drop = FALSE
  ]

  permuted$covariance$center <- robustness$covariance$center[
    permutation,
    permutation,
    drop = FALSE
  ]

  permuted$covariance$dispersion <-
    robustness$covariance$dispersion[
      vech_permutation,
      vech_permutation,
      drop = FALSE
    ]

  permuted
}

test_that("rba_worst_case returns the expected object structure", {
  robustness <- make_worst_case_robustness()

  result <- rba_worst_case(
    robustness,
    c(
      asset_a = 0.40,
      asset_b = 0.60
    )
  )

  expect_s3_class(
    result,
    "rba_worst_case"
  )

  expect_named(
    result,
    c(
      "weights",
      "mean",
      "covariance",
      "metadata"
    )
  )

  expect_named(
    result$mean,
    c(
      "center_value",
      "penalty",
      "worst_case_value",
      "worst_case_parameter",
      "optimizer_unique"
    )
  )

  expect_named(
    result$covariance,
    c(
      "center_value",
      "penalty",
      "worst_case_value",
      "worst_case_parameter",
      "optimizer_unique"
    )
  )
})


test_that("rba_worst_case delegates to the closed-form operators", {
  robustness <- make_worst_case_robustness()

  weights <- c(
    asset_a = -0.25,
    asset_b = 1.15
  )

  result <- rba_worst_case(
    robustness,
    weights
  )

  expected_mean <- compute_worst_case_mean(
    robustness,
    weights
  )

  expected_covariance <- compute_worst_case_covariance(
    robustness,
    weights
  )

  expect_identical(
    result$mean,
    expected_mean
  )

  expect_identical(
    result$covariance,
    expected_covariance
  )
})


test_that("rba_worst_case accepts short and leveraged portfolios", {
  robustness <- make_worst_case_robustness()

  weights <- c(
    asset_a = -0.50,
    asset_b = 1.80
  )

  expect_no_error(
    result <- rba_worst_case(
      robustness,
      weights
    )
  )

  expect_identical(
    result$weights,
    weights
  )

  expect_true(
    is.finite(result$mean$worst_case_value)
  )

  expect_true(
    is.finite(result$covariance$worst_case_value)
  )
})


test_that("rba_worst_case propagates names to unnamed weights", {
  robustness <- make_worst_case_robustness()

  result <- rba_worst_case(
    robustness,
    c(0.35, 0.65)
  )

  expect_identical(
    names(result$weights),
    c(
      "asset_a",
      "asset_b"
    )
  )

  expect_equal(
    unname(result$weights),
    c(0.35, 0.65)
  )
})


test_that("rba_worst_case never silently reorders named weights", {
  robustness <- make_worst_case_robustness()

  expect_error(
    rba_worst_case(
      robustness,
      c(
        asset_b = 0.60,
        asset_a = 0.40
      )
    ),
    "must match the asset names exactly"
  )
})


test_that("rba_worst_case rejects invalid robustness objects", {
  robustness <- make_worst_case_robustness()

  expect_error(
    rba_worst_case(
      unclass(robustness),
      c(
        asset_a = 0.40,
        asset_b = 0.60
      )
    ),
    "`robustness` must be an <rba_robustness> object"
  )
})


test_that("rba_worst_case records robustness provenance", {
  robustness <- make_worst_case_robustness()

  result <- rba_worst_case(
    robustness,
    c(
      asset_a = 0.40,
      asset_b = 0.60
    )
  )

  expect_identical(
    result$metadata$n_assets,
    robustness$metadata$n_assets
  )

  expect_identical(
    result$metadata$representation,
    robustness$metadata$representation
  )

  expect_identical(
    result$metadata$method,
    "closed_form"
  )

  expect_identical(
    result$metadata$mean_level,
    robustness$mean$level
  )

  expect_identical(
    result$metadata$covariance_level,
    robustness$covariance$level
  )

  expect_identical(
    result$metadata$mean_calibration,
    robustness$mean$calibration
  )

  expect_identical(
    result$metadata$covariance_calibration,
    robustness$covariance$calibration
  )

  expect_false(
    result$metadata$zero_weights
  )
})


test_that("zero portfolio has canonical non-unique worst-case parameters", {
  robustness <- make_worst_case_robustness()

  result <- rba_worst_case(
    robustness,
    c(0, 0)
  )

  expect_true(
    result$metadata$zero_weights
  )

  expect_false(
    result$mean$optimizer_unique
  )

  expect_false(
    result$covariance$optimizer_unique
  )

  expect_identical(
    result$mean$worst_case_parameter,
    robustness$mean$center
  )

  expect_identical(
    result$covariance$worst_case_parameter,
    robustness$covariance$center
  )

  expect_equal(
    result$mean$worst_case_value,
    0
  )

  expect_equal(
    result$covariance$worst_case_value,
    0
  )
})


test_that("rba_worst_case is equivariant to asset permutation", {
  robustness <- make_worst_case_robustness()

  weights <- c(
    asset_a = -0.30,
    asset_b = 1.20
  )

  permutation <- c(2L, 1L)

  original <- rba_worst_case(
    robustness,
    weights
  )

  permuted_robustness <- permute_worst_case_robustness(
    robustness,
    permutation
  )

  permuted_weights <- weights[
    permutation
  ]

  permuted <- rba_worst_case(
    permuted_robustness,
    permuted_weights
  )

  expect_equal(
    permuted$mean$center_value,
    original$mean$center_value,
    tolerance = 1e-12
  )

  expect_equal(
    permuted$mean$penalty,
    original$mean$penalty,
    tolerance = 1e-12
  )

  expect_equal(
    permuted$mean$worst_case_value,
    original$mean$worst_case_value,
    tolerance = 1e-12
  )

  expect_equal(
    permuted$covariance$center_value,
    original$covariance$center_value,
    tolerance = 1e-12
  )

  expect_equal(
    permuted$covariance$penalty,
    original$covariance$penalty,
    tolerance = 1e-12
  )

  expect_equal(
    permuted$covariance$worst_case_value,
    original$covariance$worst_case_value,
    tolerance = 1e-12
  )

  expect_equal(
    permuted$mean$worst_case_parameter,
    original$mean$worst_case_parameter[
      permutation
    ],
    tolerance = 1e-12
  )

  expect_equal(
    permuted$covariance$worst_case_parameter,
    original$covariance$worst_case_parameter[
      permutation,
      permutation,
      drop = FALSE
    ],
    tolerance = 1e-12
  )
})


test_that("rba_worst_case preserves permuted asset names", {
  robustness <- make_worst_case_robustness()

  permutation <- c(2L, 1L)

  permuted_robustness <- permute_worst_case_robustness(
    robustness,
    permutation
  )

  weights <- c(
    asset_b = 0.70,
    asset_a = 0.30
  )

  result <- rba_worst_case(
    permuted_robustness,
    weights
  )

  expect_identical(
    names(result$weights),
    c(
      "asset_b",
      "asset_a"
    )
  )

  expect_identical(
    names(result$mean$worst_case_parameter),
    c(
      "asset_b",
      "asset_a"
    )
  )

  expect_identical(
    dimnames(result$covariance$worst_case_parameter),
    list(
      c(
        "asset_b",
        "asset_a"
      ),
      c(
        "asset_b",
        "asset_a"
      )
    )
  )
})


test_that("rba_worst_case does not mutate its inputs", {
  robustness <- make_worst_case_robustness()

  weights <- c(
    asset_a = 0.40,
    asset_b = 0.60
  )

  robustness_before <- robustness
  weights_before <- weights

  rba_worst_case(
    robustness,
    weights
  )

  expect_identical(
    robustness,
    robustness_before
  )

  expect_identical(
    weights,
    weights_before
  )
})

test_that("summary.rba_worst_case returns expected structure", {
  robustness <- make_worst_case_robustness()

  result <- rba_worst_case(
    robustness,
    c(
      asset_a = -0.40,
      asset_b = 1.30
    )
  )

  result_summary <- summary(
    result
  )

  expect_s3_class(
    result_summary,
    "summary_rba_worst_case"
  )

  expect_named(
    result_summary,
    c(
      "portfolio",
      "mean",
      "covariance",
      "metadata"
    )
  )

  expect_named(
    result_summary$portfolio,
    c(
      "n_assets",
      "net_exposure",
      "gross_exposure",
      "n_long",
      "n_short",
      "n_zero"
    )
  )

  expect_named(
    result_summary$mean,
    c(
      "level",
      "calibration",
      "center_value",
      "penalty",
      "worst_case_value",
      "optimizer_unique"
    )
  )

  expect_named(
    result_summary$covariance,
    c(
      "level",
      "calibration",
      "center_value",
      "penalty",
      "worst_case_value",
      "optimizer_unique"
    )
  )
})


test_that("summary reports portfolio exposure correctly", {
  robustness <- make_worst_case_robustness()

  result <- rba_worst_case(
    robustness,
    c(
      asset_a = -0.40,
      asset_b = 1.30
    )
  )

  result_summary <- summary(
    result
  )

  expect_equal(
    result_summary$portfolio$net_exposure,
    0.90
  )

  expect_equal(
    result_summary$portfolio$gross_exposure,
    1.70
  )

  expect_identical(
    result_summary$portfolio$n_long,
    1L
  )

  expect_identical(
    result_summary$portfolio$n_short,
    1L
  )

  expect_identical(
    result_summary$portfolio$n_zero,
    0L
  )
})


test_that("summary preserves worst-case values", {
  robustness <- make_worst_case_robustness()

  result <- rba_worst_case(
    robustness,
    c(
      asset_a = 0.35,
      asset_b = 0.65
    )
  )

  result_summary <- summary(
    result
  )

  expect_identical(
    result_summary$mean$center_value,
    result$mean$center_value
  )

  expect_identical(
    result_summary$mean$penalty,
    result$mean$penalty
  )

  expect_identical(
    result_summary$mean$worst_case_value,
    result$mean$worst_case_value
  )

  expect_identical(
    result_summary$covariance$center_value,
    result$covariance$center_value
  )

  expect_identical(
    result_summary$covariance$penalty,
    result$covariance$penalty
  )

  expect_identical(
    result_summary$covariance$worst_case_value,
    result$covariance$worst_case_value
  )
})


test_that("summary preserves calibration semantics", {
  robustness <- make_worst_case_robustness()

  result <- rba_worst_case(
    robustness,
    c(
      asset_a = 0.40,
      asset_b = 0.60
    )
  )

  result_summary <- summary(
    result
  )

  expect_identical(
    result_summary$mean$level,
    robustness$mean$level
  )

  expect_identical(
    result_summary$mean$calibration,
    "multivariate_t_exact"
  )

  expect_identical(
    result_summary$covariance$level,
    robustness$covariance$level
  )

  expect_identical(
    result_summary$covariance$calibration,
    "chi_square_approximation"
  )
})


test_that("summary records optimizer uniqueness", {
  robustness <- make_worst_case_robustness()

  regular <- rba_worst_case(
    robustness,
    c(
      asset_a = 0.40,
      asset_b = 0.60
    )
  )

  zero <- rba_worst_case(
    robustness,
    c(0, 0)
  )

  regular_summary <- summary(
    regular
  )

  zero_summary <- summary(
    zero
  )

  expect_true(
    regular_summary$mean$optimizer_unique
  )

  expect_true(
    regular_summary$covariance$optimizer_unique
  )

  expect_false(
    zero_summary$mean$optimizer_unique
  )

  expect_false(
    zero_summary$covariance$optimizer_unique
  )
})


test_that("print.rba_worst_case is compact and informative", {
  robustness <- make_worst_case_robustness()

  result <- rba_worst_case(
    robustness,
    c(
      asset_a = 0.40,
      asset_b = 0.60
    )
  )

  returned <- NULL

  output <- cli::cli_fmt(
    {
      returned <- print(result)
    },
    collapse = TRUE,
    strip_newline = TRUE
  )

  expect_match(
    output,
    "rba_worst_case"
  )

  expect_match(
    output,
    "Mean uncertainty"
  )

  expect_match(
    output,
    "Worst-case expected return"
  )

  expect_match(
    output,
    "Covariance uncertainty"
  )

  expect_match(
    output,
    "Worst-case variance"
  )

  expect_identical(
    returned,
    result
  )
})



test_that("print.rba_worst_case reports non-unique zero portfolio", {
  robustness <- make_worst_case_robustness()

  result <- rba_worst_case(
    robustness,
    c(0, 0)
  )

  output <- cli::cli_fmt(
    {
      print(result)
    },
    collapse = TRUE,
    strip_newline = TRUE
  )

  expect_match(
    output,
    "not unique"
  )

  expect_match(
    output,
    "centers are returned"
  )
})


test_that("print.summary_rba_worst_case reports portfolio exposure", {
  robustness <- make_worst_case_robustness()

  result <- rba_worst_case(
    robustness,
    c(
      asset_a = -0.40,
      asset_b = 1.30
    )
  )

  result_summary <- summary(
    result
  )

  returned <- NULL

  output <- cli::cli_fmt(
    {
      returned <- print(result_summary)
    },
    collapse = TRUE,
    strip_newline = TRUE
  )

  expect_match(
    output,
    "Portfolio"
  )

  expect_match(
    output,
    "Net exposure"
  )

  expect_match(
    output,
    "Gross exposure"
  )

  expect_match(
    output,
    "Long positions"
  )

  expect_match(
    output,
    "Short positions"
  )

  expect_identical(
    returned,
    result_summary
  )
})


test_that("summary distinguishes exact and nominal calibration", {
  robustness <- make_worst_case_robustness()

  result <- rba_worst_case(
    robustness,
    c(
      asset_a = 0.40,
      asset_b = 0.60
    )
  )

  output <- cli::cli_fmt(
    {
      print(
        summary(result)
      )
    },
    collapse = TRUE,
    strip_newline = TRUE
  )

  expect_match(
    output,
    "Posterior mass"
  )

  expect_match(
    output,
    "exact multivariate Student t"
  )

  expect_match(
    output,
    "Nominal posterior mass"
  )

  expect_match(
    output,
    "chi-square approximation"
  )
})


test_that("summary of zero portfolio reports non-unique optimizers", {
  robustness <- make_worst_case_robustness()

  result <- rba_worst_case(
    robustness,
    c(0, 0)
  )

  output <- cli::cli_fmt(
    {
      print(
        summary(result)
      )
    },
    collapse = TRUE,
    strip_newline = TRUE
  )

  expect_match(
    output,
    "Optimizer unique.*no"
  )

  expect_match(
    output,
    "canonical optimizers"
  )
})


test_that("summary.rba_worst_case does not mutate its input", {
  robustness <- make_worst_case_robustness()

  result <- rba_worst_case(
    robustness,
    c(
      asset_a = 0.40,
      asset_b = 0.60
    )
  )

  result_before <- result

  summary(
    result
  )

  expect_identical(
    result,
    result_before
  )
})
