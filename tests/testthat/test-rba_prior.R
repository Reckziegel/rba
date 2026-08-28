make_prior_inputs <- function() {
  asset_names <- c("asset_a", "asset_b")

  mean <- c(
    asset_a = 0.01,
    asset_b = 0.015
  )

  covariance <- matrix(
    c(
      0.04, 0.01,
      0.01, 0.09
    ),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(asset_names, asset_names)
  )

  list(
    mean = mean,
    covariance = covariance
  )
}


test_that("rba_prior() creates an rba_prior object", {
  inputs <- make_prior_inputs()

  prior <- rba_prior(
    mean = inputs$mean,
    covariance = inputs$covariance,
    mean_weight = 0.8,
    covariance_weight = 0.5
  )

  expect_s3_class(prior, "rba_prior")

  expect_identical(
    names(prior),
    c(
      "mean",
      "covariance",
      "mean_weight",
      "covariance_weight"
    )
  )

  expect_equal(prior$mean, inputs$mean)
  expect_equal(prior$covariance, inputs$covariance)
  expect_equal(prior$mean_weight, 0.8)
  expect_equal(prior$covariance_weight, 0.5)
})


test_that("rba_prior() propagates mean names to covariance", {
  inputs <- make_prior_inputs()

  prior <- rba_prior(
    mean = inputs$mean,
    covariance = unname(inputs$covariance),
    mean_weight = 0.5,
    covariance_weight = 0.5
  )

  expect_identical(
    rownames(prior$covariance),
    names(inputs$mean)
  )

  expect_identical(
    colnames(prior$covariance),
    names(inputs$mean)
  )
})


test_that("rba_prior() propagates covariance names to mean", {
  inputs <- make_prior_inputs()

  prior <- rba_prior(
    mean = unname(inputs$mean),
    covariance = inputs$covariance,
    mean_weight = 0.5,
    covariance_weight = 0.5
  )

  expect_identical(
    names(prior$mean),
    rownames(inputs$covariance)
  )
})


test_that("rba_prior() permits unnamed assets", {
  inputs <- make_prior_inputs()

  prior <- rba_prior(
    mean = unname(inputs$mean),
    covariance = unname(inputs$covariance),
    mean_weight = 0.5,
    covariance_weight = 0.5
  )

  expect_null(names(prior$mean))
  expect_null(dimnames(prior$covariance))
})


test_that("rba_prior() rejects invalid mean inputs", {
  inputs <- make_prior_inputs()

  expect_error(
    rba_prior(
      mean = character(),
      covariance = inputs$covariance,
      mean_weight = 0.5,
      covariance_weight = 0.5
    ),
    "non-empty numeric vector"
  )

  expect_error(
    rba_prior(
      mean = matrix(c(0.01, 0.02), ncol = 1),
      covariance = inputs$covariance,
      mean_weight = 0.5,
      covariance_weight = 0.5
    ),
    "non-empty numeric vector"
  )
})


test_that("rba_prior() rejects non-finite mean values", {
  inputs <- make_prior_inputs()

  mean_na <- c(
    asset_a = 0.01,
    asset_b = NA_real_
  )

  mean_inf <- c(
    asset_a = 0.01,
    asset_b = Inf
  )

  expect_error(
    rba_prior(
      mean = mean_na,
      covariance = inputs$covariance,
      mean_weight = 0.5,
      covariance_weight = 0.5
    ),
    "finite values"
  )

  expect_error(
    rba_prior(
      mean = mean_inf,
      covariance = inputs$covariance,
      mean_weight = 0.5,
      covariance_weight = 0.5
    ),
    "finite values"
  )
})


test_that("rba_prior() rejects non-matrix covariance inputs", {
  inputs <- make_prior_inputs()

  expect_error(
    rba_prior(
      mean = inputs$mean,
      covariance = c(0.04, 0.01, 0.01, 0.09),
      mean_weight = 0.5,
      covariance_weight = 0.5
    ),
    "numeric matrix"
  )
})


test_that("rba_prior() rejects non-square covariance matrices", {
  mean <- c(
    asset_a = 0.01,
    asset_b = 0.015
  )

  covariance <- matrix(seq_len(6), nrow = 2)

  expect_error(
    rba_prior(
      mean = mean,
      covariance = covariance,
      mean_weight = 0.5,
      covariance_weight = 0.5
    ),
    "square matrix"
  )
})


test_that("rba_prior() rejects incompatible covariance dimensions", {
  mean <- c(
    asset_a = 0.01,
    asset_b = 0.015
  )

  expect_error(
    rba_prior(
      mean = mean,
      covariance = diag(3),
      mean_weight = 0.5,
      covariance_weight = 0.5
    ),
    "incompatible dimensions"
  )
})


test_that("rba_prior() rejects non-finite covariance values", {
  inputs <- make_prior_inputs()

  covariance <- inputs$covariance
  covariance[1, 1] <- Inf

  expect_error(
    rba_prior(
      mean = inputs$mean,
      covariance = covariance,
      mean_weight = 0.5,
      covariance_weight = 0.5
    ),
    "finite values"
  )
})


test_that("rba_prior() rejects non-symmetric covariance matrices", {
  inputs <- make_prior_inputs()

  covariance <- matrix(
    c(
      0.04, 0.02,
      0.01, 0.09
    ),
    nrow = 2,
    byrow = TRUE
  )

  expect_error(
    rba_prior(
      mean = unname(inputs$mean),
      covariance = covariance,
      mean_weight = 0.5,
      covariance_weight = 0.5
    ),
    "symmetric"
  )
})


test_that("rba_prior() rejects covariance matrices that are not positive definite", {
  inputs <- make_prior_inputs()

  covariance <- matrix(
    c(
      1, 2,
      2, 1
    ),
    nrow = 2
  )

  expect_error(
    rba_prior(
      mean = unname(inputs$mean),
      covariance = covariance,
      mean_weight = 0.5,
      covariance_weight = 0.5
    ),
    "positive definite"
  )
})


test_that("rba_prior() rejects duplicated asset names", {
  inputs <- make_prior_inputs()

  mean <- inputs$mean
  names(mean) <- c("asset_a", "asset_a")

  expect_error(
    rba_prior(
      mean = mean,
      covariance = unname(inputs$covariance),
      mean_weight = 0.5,
      covariance_weight = 0.5
    ),
    "unique"
  )
})


test_that("rba_prior() rejects incomplete covariance dimnames", {
  inputs <- make_prior_inputs()

  covariance <- unname(inputs$covariance)

  dimnames(covariance) <- list(
    c("asset_a", "asset_b"),
    NULL
  )

  expect_error(
    rba_prior(
      mean = unname(inputs$mean),
      covariance = covariance,
      mean_weight = 0.5,
      covariance_weight = 0.5
    ),
    "both row and column names"
  )
})


test_that("rba_prior() rejects inconsistent covariance dimnames", {
  inputs <- make_prior_inputs()

  covariance <- inputs$covariance

  dimnames(covariance) <- list(
    c("asset_a", "asset_b"),
    c("asset_a", "asset_c")
  )

  expect_error(
    rba_prior(
      mean = unname(inputs$mean),
      covariance = covariance,
      mean_weight = 0.5,
      covariance_weight = 0.5
    ),
    "must be identical"
  )
})


test_that("rba_prior() rejects inconsistent asset names", {
  inputs <- make_prior_inputs()

  mean <- c(
    asset_b = 0.01,
    asset_a = 0.015
  )

  expect_error(
    rba_prior(
      mean = mean,
      covariance = inputs$covariance,
      mean_weight = 0.5,
      covariance_weight = 0.5
    ),
    "same names in the same order"
  )
})


test_that("prior weights must be finite numeric scalars", {
  inputs <- make_prior_inputs()

  invalid_weights <- list(
    NA_real_,
    Inf,
    c(0.2, 0.8),
    "0.8"
  )

  for (weight in invalid_weights) {
    expect_error(
      rba_prior(
        mean = inputs$mean,
        covariance = inputs$covariance,
        mean_weight = weight,
        covariance_weight = 0.5
      )
    )

    expect_error(
      rba_prior(
        mean = inputs$mean,
        covariance = inputs$covariance,
        mean_weight = 0.5,
        covariance_weight = weight
      )
    )
  }
})


test_that("prior weights must be strictly between zero and one", {
  inputs <- make_prior_inputs()

  invalid_weights <- c(
    -0.1,
    0,
    1,
    1.1
  )

  for (weight in invalid_weights) {
    expect_error(
      rba_prior(
        mean = inputs$mean,
        covariance = inputs$covariance,
        mean_weight = weight,
        covariance_weight = 0.5
      ),
      "strictly between 0 and 1"
    )

    expect_error(
      rba_prior(
        mean = inputs$mean,
        covariance = inputs$covariance,
        mean_weight = 0.5,
        covariance_weight = weight
      ),
      "strictly between 0 and 1"
    )
  }
})


test_that("prior weights close to the boundaries are allowed", {
  inputs <- make_prior_inputs()

  prior <- rba_prior(
    mean = inputs$mean,
    covariance = inputs$covariance,
    mean_weight = 1e-6,
    covariance_weight = 1 - 1e-6
  )

  expect_equal(prior$mean_weight, 1e-6)
  expect_equal(prior$covariance_weight, 1 - 1e-6)
})


test_that("prior_weight_to_strength() converts weight to pseudo-observations", {
  expect_equal(
    prior_weight_to_strength(
      weight = 0.2,
      n_obs = 100
    ),
    25
  )

  expect_equal(
    prior_weight_to_strength(
      weight = 0.5,
      n_obs = 100
    ),
    100
  )

  expect_equal(
    prior_weight_to_strength(
      weight = 0.8,
      n_obs = 100
    ),
    400
  )
})


test_that("mean_weight has the intended posterior interpretation", {
  n_obs <- 100
  weight <- 0.8

  prior_mean <- c(0.02, 0.03)
  sample_mean <- c(0.01, 0.015)

  mean_strength <- prior_weight_to_strength(
    weight = weight,
    n_obs = n_obs
  )

  posterior_mean <- (
    mean_strength * prior_mean +
      n_obs * sample_mean
  ) / (
    mean_strength + n_obs
  )

  expected <- weight * prior_mean +
    (1 - weight) * sample_mean

  expect_equal(
    posterior_mean,
    expected
  )
})


test_that("covariance_weight has the intended relative interpretation", {
  n_obs <- 100
  weight <- 0.8

  prior_covariance <- matrix(
    c(
      0.04, 0.01,
      0.01, 0.09
    ),
    nrow = 2
  )

  sample_covariance <- matrix(
    c(
      0.03, 0.005,
      0.005, 0.07
    ),
    nrow = 2
  )

  covariance_strength <- prior_weight_to_strength(
    weight = weight,
    n_obs = n_obs
  )

  posterior_component <- (
    covariance_strength * prior_covariance +
      n_obs * sample_covariance
  ) / (
    covariance_strength + n_obs
  )

  expected <- weight * prior_covariance +
    (1 - weight) * sample_covariance

  expect_equal(
    posterior_component,
    expected
  )
})


test_that("permuting assets only permutes the prior", {
  inputs <- make_prior_inputs()

  prior <- rba_prior(
    mean = inputs$mean,
    covariance = inputs$covariance,
    mean_weight = 0.8,
    covariance_weight = 0.6
  )

  permutation <- c("asset_b", "asset_a")

  permuted_prior <- rba_prior(
    mean = inputs$mean[permutation],
    covariance = inputs$covariance[permutation, permutation],
    mean_weight = 0.8,
    covariance_weight = 0.6
  )

  expect_equal(
    permuted_prior$mean,
    prior$mean[permutation]
  )

  expect_equal(
    permuted_prior$covariance,
    prior$covariance[permutation, permutation]
  )
})


test_that("renaming assets does not change prior values", {
  inputs <- make_prior_inputs()

  renamed_mean <- unname(inputs$mean)
  names(renamed_mean) <- c("x", "y")

  renamed_covariance <- unname(inputs$covariance)

  dimnames(renamed_covariance) <- list(
    c("x", "y"),
    c("x", "y")
  )

  prior <- rba_prior(
    mean = renamed_mean,
    covariance = renamed_covariance,
    mean_weight = 0.8,
    covariance_weight = 0.6
  )

  expect_equal(
    unname(prior$mean),
    unname(inputs$mean)
  )

  expect_equal(
    unname(prior$covariance),
    unname(inputs$covariance)
  )
})


test_that("print.rba_prior() is concise and returns invisibly", {
  inputs <- make_prior_inputs()

  prior <- rba_prior(
    mean = inputs$mean,
    covariance = inputs$covariance,
    mean_weight = 0.8,
    covariance_weight = 0.6
  )

  output <- capture.output(
    returned <- print(prior)
  )

  output <- paste(output, collapse = "\n")

  expect_match(output, "<rba_prior>", fixed = TRUE)
  expect_match(output, "Assets: 2", fixed = TRUE)
  expect_match(output, "Mean prior weight: 80%", fixed = TRUE)
  expect_match(output, "Covariance prior weight: 60%", fixed = TRUE)
  expect_match(output, "relative", fixed = TRUE)

  expect_identical(returned, prior)
})
