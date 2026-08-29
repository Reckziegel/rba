make_frontier_fit <- function() {
  asset_names <- c(
    "asset_a",
    "asset_b"
  )

  returns <- matrix(
    c(
      -0.02,  0.01,
      0.01, -0.01,
      0.03,  0.02,
      -0.01,  0.00,
      0.02,  0.03,
      0.04,  0.01
    ),
    nrow = 6,
    byrow = TRUE,
    dimnames = list(
      NULL,
      asset_names
    )
  )

  prior_covariance <- diag(
    c(
      0.02,
      0.03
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
        0.015
      ),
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


make_frontier_robustness <- function(fit) {
  rba_robustness(
    fit = fit,
    mean_level = 0.95,
    covariance_level = 0.95
  )
}


test_that("frontier model levels have canonical order", {
  expect_identical(
    rba_frontier_model_levels(),
    c(
      "sample",
      "bayesian",
      "robust"
    )
  )
})


test_that("Bayesian frontier covariance is posterior covariance mode", {
  fit <- make_frontier_fit()

  n_assets <- length(
    fit$posterior$mean
  )

  covariance_strength <-
    fit$posterior$covariance_strength

  expected <- covariance_strength /
    (covariance_strength + n_assets + 1) *
    fit$posterior$covariance

  actual <- rba_frontier_bayesian_covariance(
    fit
  )

  expect_equal(
    actual,
    expected,
    tolerance = 0
  )

  expect_identical(
    dimnames(actual),
    dimnames(fit$posterior$covariance)
  )
})


test_that("frontier specifications preserve canonical model order", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(fit)

  specifications <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )

  expect_s3_class(
    specifications,
    "rba_frontier_specifications"
  )

  expect_identical(
    names(specifications),
    c(
      "sample",
      "bayesian",
      "robust"
    )
  )
})


test_that("sample frontier specification uses sample statistics", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(fit)

  specification <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )$sample

  expect_identical(
    specification$model,
    "sample"
  )

  expect_identical(
    specification$problem_family,
    "mean_variance"
  )

  expect_identical(
    specification$expected_returns,
    fit$sample$mean
  )

  expect_identical(
    specification$covariance,
    fit$sample$covariance
  )
})


test_that("Bayesian frontier specification uses posterior mode covariance", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(fit)

  specification <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )$bayesian

  expect_identical(
    specification$model,
    "bayesian"
  )

  expect_identical(
    specification$problem_family,
    "mean_variance"
  )

  expect_identical(
    specification$expected_returns,
    fit$posterior$mean
  )

  expect_equal(
    specification$covariance,
    robustness$covariance$center,
    tolerance = 0
  )
})


test_that("robust frontier specification uses mean uncertainty set", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(fit)

  specification <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )$robust

  expect_identical(
    specification$model,
    "robust"
  )

  expect_identical(
    specification$problem_family,
    "robust"
  )

  expect_identical(
    specification$mean_center,
    robustness$mean$center
  )

  expect_identical(
    specification$mean_dispersion,
    robustness$mean$dispersion
  )

  expect_identical(
    specification$mean_radius,
    robustness$mean$radius
  )
})


test_that("frontier specifications preserve asset identity", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(fit)

  specifications <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )

  assets <- names(
    fit$posterior$mean
  )

  expect_identical(
    names(specifications$sample$expected_returns),
    assets
  )

  expect_identical(
    colnames(specifications$sample$covariance),
    assets
  )

  expect_identical(
    names(specifications$bayesian$expected_returns),
    assets
  )

  expect_identical(
    colnames(specifications$bayesian$covariance),
    assets
  )

  expect_identical(
    names(specifications$robust$mean_center),
    assets
  )

  expect_identical(
    colnames(specifications$robust$mean_dispersion),
    assets
  )
})


test_that("frontier rejects robustness with reordered assets", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(fit)

  robustness$mean$center <-
    robustness$mean$center[
      rev(names(robustness$mean$center))
    ]

  expect_error(
    rba_frontier_specifications(
      fit = fit,
      robustness = robustness
    ),
    "Asset names and order must match exactly"
  )
})


test_that("frontier rejects robustness from incompatible posterior mean", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(fit)

  robustness$mean$center[[1]] <-
    robustness$mean$center[[1]] + 1

  expect_error(
    rba_frontier_specifications(
      fit = fit,
      robustness = robustness
    ),
    "robust mean center does not match"
  )
})


test_that("frontier rejects incompatible posterior strengths", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(fit)

  robustness$posterior$mean_strength <-
    robustness$posterior$mean_strength + 1

  expect_error(
    rba_frontier_specifications(
      fit = fit,
      robustness = robustness
    ),
    "Posterior mean strengths do not match"
  )
})


test_that("frontier rejects incompatible covariance center", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(fit)

  robustness$covariance$center[1, 1] <-
    robustness$covariance$center[1, 1] + 1

  expect_error(
    rba_frontier_specifications(
      fit = fit,
      robustness = robustness
    ),
    "robust covariance center does not match"
  )
})


test_that("frontier n_points accepts integer-like values", {
  expect_identical(
    rba_validate_frontier_n_points(25L),
    25L
  )

  expect_identical(
    rba_validate_frontier_n_points(25),
    25L
  )

  expect_identical(
    rba_validate_frontier_n_points(2),
    2L
  )
})


test_that("frontier n_points rejects invalid values", {
  invalid <- list(
    1L,
    0,
    -1,
    2.5,
    Inf,
    NA_real_,
    c(10, 20),
    "25",
    TRUE
  )

  for (value in invalid) {
    expect_error(
      rba_validate_frontier_n_points(
        value
      ),
      "n_points"
    )
  }
})


test_that("frontier solver families have canonical order", {
  expect_identical(
    rba_frontier_solver_families(),
    c(
      "mean_variance",
      "robust"
    )
  )
})


test_that("frontier solvers are normalized to canonical order", {
  solvers <- c(
    robust = "ecos",
    mean_variance = "osqp"
  )

  result <- rba_validate_frontier_solvers(
    solvers
  )

  expect_identical(
    result,
    c(
      mean_variance = "osqp",
      robust = "ecos"
    )
  )
})


test_that("frontier solvers require exact supported families", {
  expect_error(
    rba_validate_frontier_solvers(
      c(
        sample = "osqp",
        robust = "ecos"
      )
    ),
    "supported solver families"
  )

  expect_error(
    rba_validate_frontier_solvers(
      c(
        mean_variance = "osqp",
        conic = "ecos"
      )
    ),
    "supported solver families"
  )
})


test_that("frontier solvers require names", {
  expect_error(
    rba_validate_frontier_solvers(
      c(
        "osqp",
        "ecos"
      )
    ),
    "unique, non-missing names"
  )
})


test_that("frontier solvers reject missing and empty solver names", {
  expect_error(
    rba_validate_frontier_solvers(
      c(
        mean_variance = "",
        robust = "ecos"
      )
    ),
    "non-missing, non-empty"
  )

  expect_error(
    rba_validate_frontier_solvers(
      c(
        mean_variance = NA_character_,
        robust = "ecos"
      )
    ),
    "non-missing, non-empty"
  )
})


test_that("empty frontier control expands to both solver families", {
  result <- rba_validate_frontier_control(
    list()
  )

  expect_identical(
    names(result),
    c(
      "mean_variance",
      "robust"
    )
  )

  expect_identical(
    result$mean_variance,
    list()
  )

  expect_identical(
    result$robust,
    list()
  )
})


test_that("partial frontier control fills missing family with empty list", {
  robust_control <- list(
    maxit = 1000L
  )

  result <- rba_validate_frontier_control(
    list(
      robust = robust_control
    )
  )

  expect_identical(
    result$mean_variance,
    list()
  )

  expect_identical(
    result$robust,
    robust_control
  )
})


test_that("frontier control is normalized to canonical order", {
  control <- list(
    robust = list(
      maxit = 1000L
    ),
    mean_variance = list(
      verbose = FALSE
    )
  )

  result <- rba_validate_frontier_control(
    control
  )

  expect_identical(
    names(result),
    c(
      "mean_variance",
      "robust"
    )
  )

  expect_identical(
    result$mean_variance,
    list(
      verbose = FALSE
    )
  )

  expect_identical(
    result$robust,
    list(
      maxit = 1000L
    )
  )
})


test_that("frontier control rejects flat solver arguments", {
  expect_error(
    rba_validate_frontier_control(
      list(
        maxit = 1000L
      )
    ),
    "unsupported solver families"
  )
})


test_that("frontier control rejects unnamed non-empty lists", {
  expect_error(
    rba_validate_frontier_control(
      list(
        list(),
        list()
      )
    ),
    "named list"
  )
})


test_that("frontier control rejects non-list family controls", {
  expect_error(
    rba_validate_frontier_control(
      list(
        robust = 1000L
      )
    ),
    "must itself be a list"
  )
})


test_that("frontier control rejects unsupported families", {
  expect_error(
    rba_validate_frontier_control(
      list(
        quadratic = list()
      )
    ),
    "unsupported solver families"
  )
})


test_that("frontier solver configuration follows problem family", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(
    fit
  )

  specifications <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )

  solvers <- rba_validate_frontier_solvers(
    c(
      mean_variance = "osqp",
      robust = "ecos"
    )
  )

  control <- rba_validate_frontier_control(
    list(
      mean_variance = list(
        verbose = FALSE
      ),
      robust = list(
        maxit = 1000L
      )
    )
  )

  sample_config <- rba_frontier_solver_configuration(
    specification = specifications$sample,
    solvers = solvers,
    control = control
  )

  bayesian_config <- rba_frontier_solver_configuration(
    specification = specifications$bayesian,
    solvers = solvers,
    control = control
  )

  robust_config <- rba_frontier_solver_configuration(
    specification = specifications$robust,
    solvers = solvers,
    control = control
  )

  expect_identical(
    sample_config$solver,
    "osqp"
  )

  expect_identical(
    bayesian_config$solver,
    "osqp"
  )

  expect_identical(
    robust_config$solver,
    "ecos"
  )

  expect_identical(
    sample_config$control,
    list(
      verbose = FALSE
    )
  )

  expect_identical(
    robust_config$control,
    list(
      maxit = 1000L
    )
  )
})


test_that("frontier weights preserve exact asset identity", {
  weights <- c(
    asset_a = 0.4,
    asset_b = 0.6
  )

  expect_identical(
    rba_validate_frontier_weights(
      weights = weights,
      assets = c(
        "asset_a",
        "asset_b"
      )
    ),
    weights
  )
})


test_that("frontier weights reject reordered assets", {
  weights <- c(
    asset_b = 0.6,
    asset_a = 0.4
  )

  expect_error(
    rba_validate_frontier_weights(
      weights = weights,
      assets = c(
        "asset_a",
        "asset_b"
      )
    ),
    "names and order must match exactly"
  )
})


test_that("frontier weights reject incompatible length", {
  expect_error(
    rba_validate_frontier_weights(
      weights = c(
        asset_a = 1
      ),
      assets = c(
        "asset_a",
        "asset_b"
      )
    ),
    "incompatible length"
  )
})


test_that("frontier weights reject non-finite values", {
  expect_error(
    rba_validate_frontier_weights(
      weights = c(
        asset_a = NA_real_,
        asset_b = 1
      ),
      assets = c(
        "asset_a",
        "asset_b"
      )
    ),
    "finite values"
  )
})


test_that("frontier weights allow shorts and leverage", {
  weights <- c(
    asset_a = 1.5,
    asset_b = -0.5
  )

  expect_identical(
    rba_validate_frontier_weights(
      weights = weights,
      assets = names(weights)
    ),
    weights
  )
})


test_that("frontier evaluation constructs volatility from variance", {
  evaluation <- rba_frontier_evaluation(
    decision_return = 0.05,
    decision_variance = 0.04
  )

  expect_identical(
    evaluation$decision_return,
    0.05
  )

  expect_identical(
    evaluation$decision_variance,
    0.04
  )

  expect_equal(
    evaluation$decision_volatility,
    0.2,
    tolerance = 0
  )

  expect_true(
    is.na(evaluation$nominal_return)
  )

  expect_true(
    is.na(evaluation$nominal_variance)
  )

  expect_true(
    is.na(evaluation$nominal_volatility)
  )
})


test_that("frontier evaluation supports nominal metrics", {
  evaluation <- rba_frontier_evaluation(
    decision_return = 0.04,
    decision_variance = 0.09,
    nominal_return = 0.06,
    nominal_variance = 0.16
  )

  expect_equal(
    evaluation$decision_volatility,
    0.3,
    tolerance = 0
  )

  expect_identical(
    evaluation$nominal_return,
    0.06
  )

  expect_identical(
    evaluation$nominal_variance,
    0.16
  )

  expect_equal(
    evaluation$nominal_volatility,
    0.4,
    tolerance = 0
  )
})


test_that("frontier evaluation rejects negative variance", {
  expect_error(
    rba_frontier_evaluation(
      decision_return = 0.05,
      decision_variance = -0.01
    ),
    "negative decision variance"
  )

  expect_error(
    rba_frontier_evaluation(
      decision_return = 0.05,
      decision_variance = 0.01,
      nominal_return = 0.06,
      nominal_variance = -0.01
    ),
    "negative nominal variance"
  )
})


test_that("frontier evaluation returns numeric scalars", {
  evaluation <- rba_frontier_evaluation(
    decision_return = matrix(
      0.05,
      nrow = 1
    ),
    decision_variance = matrix(
      0.04,
      nrow = 1
    )
  )

  expect_type(
    evaluation$decision_return,
    "double"
  )

  expect_type(
    evaluation$decision_variance,
    "double"
  )

  expect_null(
    dim(evaluation$decision_return)
  )

  expect_null(
    dim(evaluation$decision_variance)
  )

  expect_identical(
    evaluation$decision_return,
    0.05
  )

  expect_identical(
    evaluation$decision_variance,
    0.04
  )
})


test_that("sample frontier evaluation matches direct algebra", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(
    fit
  )

  specifications <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )

  weights <- c(
    asset_a = 0.35,
    asset_b = 0.65
  )

  expected_return <- as.numeric(
    crossprod(
      weights,
      fit$sample$mean
    )
  )

  expected_variance <- as.numeric(
    crossprod(
      weights,
      fit$sample$covariance %*% weights
    )
  )

  actual <- rba_frontier_mean_variance_evaluation(
    specification = specifications$sample,
    weights = weights
  )

  expect_equal(
    actual$decision_return,
    expected_return,
    tolerance = 0
  )

  expect_equal(
    actual$decision_variance,
    expected_variance,
    tolerance = 0
  )

  expect_equal(
    actual$decision_volatility,
    sqrt(expected_variance),
    tolerance = 0
  )
})


test_that("Bayesian frontier evaluation uses posterior mode covariance", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(
    fit
  )

  specifications <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )

  weights <- c(
    asset_a = 0.7,
    asset_b = 0.3
  )

  bayesian_covariance <-
    rba_frontier_bayesian_covariance(
      fit
    )

  expected_return <- as.numeric(
    crossprod(
      weights,
      fit$posterior$mean
    )
  )

  expected_variance <- as.numeric(
    crossprod(
      weights,
      bayesian_covariance %*% weights
    )
  )

  actual <- rba_frontier_mean_variance_evaluation(
    specification = specifications$bayesian,
    weights = weights
  )

  expect_equal(
    actual$decision_return,
    expected_return,
    tolerance = 0
  )

  expect_equal(
    actual$decision_variance,
    expected_variance,
    tolerance = 0
  )

  expect_equal(
    actual$decision_volatility,
    sqrt(expected_variance),
    tolerance = 0
  )
})


test_that("mean-variance evaluation supports singular covariance", {
  asset_names <- c(
    "asset_a",
    "asset_b"
  )

  specification <- list(
    model = "sample",
    problem_family = "mean_variance",
    expected_returns = stats::setNames(
      c(
        0.02,
        0.04
      ),
      asset_names
    ),
    covariance = matrix(
      c(
        1, 1,
        1, 1
      ),
      nrow = 2,
      dimnames = list(
        asset_names,
        asset_names
      )
    )
  )

  weights <- c(
    asset_a = 0.5,
    asset_b = 0.5
  )

  evaluation <- rba_frontier_mean_variance_evaluation(
    specification = specification,
    weights = weights
  )

  expect_equal(
    evaluation$decision_return,
    0.03,
    tolerance = 1e-15
  )

  expect_equal(
    evaluation$decision_variance,
    1,
    tolerance = 0
  )
})


test_that("mean-variance evaluation rejects robust specification", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(
    fit
  )

  specification <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )$robust

  weights <- c(
    asset_a = 0.5,
    asset_b = 0.5
  )

  expect_error(
    rba_frontier_mean_variance_evaluation(
      specification = specification,
      weights = weights
    ),
    "not a mean-variance problem"
  )
})

test_that("robust frontier evaluation matches rba_worst_case", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(
    fit
  )

  specifications <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )

  weights <- c(
    asset_a = 0.4,
    asset_b = 0.6
  )

  worst_case <- rba_worst_case(
    robustness = robustness,
    weights = weights
  )

  actual <- rba_frontier_robust_evaluation(
    specification = specifications$robust,
    robustness = robustness,
    weights = weights
  )

  expect_identical(
    actual$decision_return,
    as.numeric(
      worst_case$mean$worst_case_value
    )
  )

  expect_identical(
    actual$decision_variance,
    as.numeric(
      worst_case$covariance$worst_case_value
    )
  )

  expect_identical(
    actual$nominal_return,
    as.numeric(
      worst_case$mean$center_value
    )
  )

  expect_identical(
    actual$nominal_variance,
    as.numeric(
      worst_case$covariance$center_value
    )
  )
})


test_that("robust nominal metrics equal Bayesian evaluation", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(
    fit
  )

  specifications <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )

  weights <- c(
    asset_a = 0.35,
    asset_b = 0.65
  )

  robust_evaluation <- rba_frontier_robust_evaluation(
    specification = specifications$robust,
    robustness = robustness,
    weights = weights
  )

  bayesian_evaluation <-
    rba_frontier_mean_variance_evaluation(
      specification = specifications$bayesian,
      weights = weights
    )

  expect_equal(
    robust_evaluation$nominal_return,
    bayesian_evaluation$decision_return,
    tolerance = 0
  )

  expect_equal(
    robust_evaluation$nominal_variance,
    bayesian_evaluation$decision_variance,
    tolerance = 0
  )

  expect_equal(
    robust_evaluation$nominal_volatility,
    bayesian_evaluation$decision_volatility,
    tolerance = 0
  )
})


test_that("robust evaluation preserves worst-case inequalities", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(
    fit
  )

  specification <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )$robust

  weights <- c(
    asset_a = 0.7,
    asset_b = 0.3
  )

  evaluation <- rba_frontier_robust_evaluation(
    specification = specification,
    robustness = robustness,
    weights = weights
  )

  expect_lte(
    evaluation$decision_return,
    evaluation$nominal_return
  )

  expect_gte(
    evaluation$decision_variance,
    evaluation$nominal_variance
  )

  expect_gte(
    evaluation$decision_volatility,
    evaluation$nominal_volatility
  )
})


test_that("robust evaluation supports shorts and leverage", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(
    fit
  )

  specification <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )$robust

  weights <- c(
    asset_a = 1.5,
    asset_b = -0.5
  )

  evaluation <- rba_frontier_robust_evaluation(
    specification = specification,
    robustness = robustness,
    weights = weights
  )

  expect_true(
    is.finite(evaluation$decision_return)
  )

  expect_true(
    is.finite(evaluation$decision_variance)
  )

  expect_true(
    is.finite(evaluation$decision_volatility)
  )
})


test_that("robust evaluation handles zero portfolio exactly", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(
    fit
  )

  specification <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )$robust

  weights <- c(
    asset_a = 0,
    asset_b = 0
  )

  evaluation <- rba_frontier_robust_evaluation(
    specification = specification,
    robustness = robustness,
    weights = weights
  )

  expect_identical(
    evaluation$decision_return,
    0
  )

  expect_identical(
    evaluation$decision_variance,
    0
  )

  expect_identical(
    evaluation$decision_volatility,
    0
  )

  expect_identical(
    evaluation$nominal_return,
    0
  )

  expect_identical(
    evaluation$nominal_variance,
    0
  )

  expect_identical(
    evaluation$nominal_volatility,
    0
  )
})


test_that("robust evaluation rejects mean-variance specification", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(
    fit
  )

  specification <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )$sample

  weights <- c(
    asset_a = 0.5,
    asset_b = 0.5
  )

  expect_error(
    rba_frontier_robust_evaluation(
      specification = specification,
      robustness = robustness,
      weights = weights
    ),
    "not a robust problem"
  )
})


test_that("frontier portfolio evaluator dispatches sample", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(
    fit
  )

  specification <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )$sample

  weights <- c(
    asset_a = 0.4,
    asset_b = 0.6
  )

  expected <- rba_frontier_mean_variance_evaluation(
    specification = specification,
    weights = weights
  )

  actual <- rba_frontier_portfolio_evaluation(
    specification = specification,
    weights = weights
  )

  expect_identical(
    actual,
    expected
  )
})


test_that("frontier portfolio evaluator dispatches Bayesian", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(
    fit
  )

  specification <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )$bayesian

  weights <- c(
    asset_a = 0.4,
    asset_b = 0.6
  )

  expected <- rba_frontier_mean_variance_evaluation(
    specification = specification,
    weights = weights
  )

  actual <- rba_frontier_portfolio_evaluation(
    specification = specification,
    weights = weights
  )

  expect_identical(
    actual,
    expected
  )
})


test_that("frontier portfolio evaluator dispatches robust", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(
    fit
  )

  specification <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )$robust

  weights <- c(
    asset_a = 0.4,
    asset_b = 0.6
  )

  expected <- rba_frontier_robust_evaluation(
    specification = specification,
    robustness = robustness,
    weights = weights
  )

  actual <- rba_frontier_portfolio_evaluation(
    specification = specification,
    weights = weights,
    robustness = robustness
  )

  expect_identical(
    actual,
    expected
  )
})


test_that("robust portfolio dispatcher requires robustness", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(
    fit
  )

  specification <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )$robust

  weights <- c(
    asset_a = 0.5,
    asset_b = 0.5
  )

  expect_error(
    rba_frontier_portfolio_evaluation(
      specification = specification,
      weights = weights
    ),
    "robustness.*required"
  )
})


test_that("frontier portfolio evaluator rejects invalid family", {
  specification <- list(
    problem_family = "unknown"
  )

  expect_error(
    rba_frontier_portfolio_evaluation(
      specification = specification,
      weights = numeric()
    ),
    "invalid problem family"
  )
})

make_frontier_compiled_constraints <- function() {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    ),
    fully_invested = TRUE,
    long_only = TRUE
  )

  rba_compile_constraints(
    constraints
  )
}


make_frontier_mock_roi_result <- function(
    problem,
    weights,
    solver,
    risk_auxiliary = 0
) {
  solution <- numeric(
    nrow(problem$variables)
  )

  weight_indices <- which(
    problem$variables$role == "weight"
  )

  solution[weight_indices] <- unname(
    weights
  )

  risk_indices <- which(
    problem$variables$role == "risk_auxiliary"
  )

  if (length(risk_indices) > 0L) {
    solution[risk_indices] <- risk_auxiliary
  }

  list(
    status = "optimal",
    solution = solution,
    objective_value = -999,
    solver = solver,
    raw_status = list(
      msg = list(
        symbol = "MOCK_OPTIMAL",
        message = "Mock optimal solution"
      )
    )
  )
}

test_that("minimum-risk builder dispatches sample to quadratic program", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(
    fit
  )

  specification <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )$sample

  compiled <- make_frontier_compiled_constraints()

  problem <- rba_frontier_minimum_risk_problem(
    specification = specification,
    compiled = compiled
  )

  expect_identical(
    problem$metadata$task,
    "minimum_risk"
  )

  expect_identical(
    problem$metadata$problem_type,
    "quadratic_program"
  )

  expect_null(
    problem$metadata$target
  )

  expect_false(
    any(
      problem$variables$role == "risk_auxiliary"
    )
  )
})


test_that("minimum-risk builder dispatches Bayesian to quadratic program", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(
    fit
  )

  specification <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )$bayesian

  compiled <- make_frontier_compiled_constraints()

  problem <- rba_frontier_minimum_risk_problem(
    specification = specification,
    compiled = compiled
  )

  expect_identical(
    problem$metadata$task,
    "minimum_risk"
  )

  expect_identical(
    problem$metadata$problem_type,
    "quadratic_program"
  )

  expect_null(
    problem$metadata$target
  )
})


test_that("minimum-risk builder dispatches robust to SOCP", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(
    fit
  )

  specification <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )$robust

  compiled <- make_frontier_compiled_constraints()

  problem <- rba_frontier_minimum_risk_problem(
    specification = specification,
    compiled = compiled
  )

  expect_identical(
    problem$metadata$task,
    "minimum_risk"
  )

  expect_identical(
    problem$metadata$problem_type,
    "second_order_cone_program"
  )

  expect_null(
    problem$metadata$target
  )

  expect_identical(
    tail(
      problem$variables$role,
      1L
    ),
    "risk_auxiliary"
  )
})


test_that("minimum-risk builder rejects invalid problem family", {
  specification <- list(
    model = "invalid",
    problem_family = "invalid"
  )

  compiled <- make_frontier_compiled_constraints()

  expect_error(
    rba_frontier_minimum_risk_problem(
      specification = specification,
      compiled = compiled
    ),
    "invalid problem family"
  )
})

test_that("sample minimum-risk orchestration re-evaluates optimized weights", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(
    fit
  )

  specification <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )$sample

  compiled <- make_frontier_compiled_constraints()

  expected_weights <- c(
    asset_a = 0.4,
    asset_b = 0.6
  )

  captured <- new.env(
    parent = emptyenv()
  )

  testthat::local_mocked_bindings(
    rba_solve_roi_problem = function(
    problem,
    solver,
    control = list()
    ) {
      captured$task <- problem$metadata$task
      captured$solver <- solver
      captured$control <- control

      make_frontier_mock_roi_result(
        problem = problem,
        weights = expected_weights,
        solver = solver
      )
    },
    .package = "rba"
  )

  actual <- rba_frontier_minimum_risk(
    specification = specification,
    compiled = compiled,
    solver = "mock_qp",
    control = list(
      alpha = 1
    )
  )

  expected_evaluation <-
    rba_frontier_mean_variance_evaluation(
      specification = specification,
      weights = expected_weights
    )

  expect_identical(
    captured$task,
    "minimum_risk"
  )

  expect_identical(
    captured$solver,
    "mock_qp"
  )

  expect_identical(
    captured$control,
    list(
      alpha = 1
    )
  )

  expect_identical(
    actual$model,
    "sample"
  )

  expect_identical(
    actual$task,
    "minimum_risk"
  )

  expect_identical(
    actual$weights,
    expected_weights
  )

  expect_identical(
    actual$evaluation,
    expected_evaluation
  )

  expect_identical(
    actual$target_start,
    expected_evaluation$decision_return
  )

  expect_false(
    identical(
      actual$evaluation$decision_variance,
      -999
    )
  )
})

test_that("Bayesian minimum-risk uses Bayesian economic evaluation", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(
    fit
  )

  specification <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )$bayesian

  compiled <- make_frontier_compiled_constraints()

  expected_weights <- c(
    asset_a = 0.3,
    asset_b = 0.7
  )

  testthat::local_mocked_bindings(
    rba_solve_roi_problem = function(
    problem,
    solver,
    control = list()
    ) {
      make_frontier_mock_roi_result(
        problem = problem,
        weights = expected_weights,
        solver = solver
      )
    },
    .package = "rba"
  )

  actual <- rba_frontier_minimum_risk(
    specification = specification,
    compiled = compiled,
    solver = "mock_qp"
  )

  expected_evaluation <-
    rba_frontier_mean_variance_evaluation(
      specification = specification,
      weights = expected_weights
    )

  expect_identical(
    actual$weights,
    expected_weights
  )

  expect_identical(
    actual$evaluation,
    expected_evaluation
  )

  expect_identical(
    actual$target_start,
    expected_evaluation$decision_return
  )
})

test_that("robust minimum-risk ignores risk auxiliary economically", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(
    fit
  )

  specification <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )$robust

  compiled <- make_frontier_compiled_constraints()

  expected_weights <- c(
    asset_a = 0.45,
    asset_b = 0.55
  )

  testthat::local_mocked_bindings(
    rba_solve_roi_problem = function(
    problem,
    solver,
    control = list()
    ) {
      make_frontier_mock_roi_result(
        problem = problem,
        weights = expected_weights,
        solver = solver,
        risk_auxiliary = 1000000
      )
    },
    .package = "rba"
  )

  actual <- rba_frontier_minimum_risk(
    specification = specification,
    compiled = compiled,
    solver = "mock_socp",
    robustness = robustness
  )

  expected_evaluation <- rba_frontier_robust_evaluation(
    specification = specification,
    robustness = robustness,
    weights = expected_weights
  )

  expect_identical(
    actual$weights,
    expected_weights
  )

  expect_identical(
    actual$evaluation,
    expected_evaluation
  )

  expect_identical(
    actual$target_start,
    expected_evaluation$decision_return
  )

  expect_lt(
    abs(actual$evaluation$decision_return),
    1000000
  )

  expect_lt(
    actual$evaluation$decision_volatility,
    1000000
  )
})

test_that("robust minimum-risk requires robustness before solving", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(
    fit
  )

  specification <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )$robust

  compiled <- make_frontier_compiled_constraints()

  solver_called <- FALSE

  testthat::local_mocked_bindings(
    rba_solve_roi_problem = function(...) {
      solver_called <<- TRUE

      stop(
        "Solver should not have been called."
      )
    },
    .package = "rba"
  )

  expect_error(
    rba_frontier_minimum_risk(
      specification = specification,
      compiled = compiled,
      solver = "mock_socp"
    ),
    "robustness.*required"
  )

  expect_false(
    solver_called
  )
})

test_that("non-optimal minimum-risk result is a structural failure", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(
    fit
  )

  specification <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )$sample

  compiled <- make_frontier_compiled_constraints()

  testthat::local_mocked_bindings(
    rba_solve_roi_problem = function(
    problem,
    solver,
    control = list()
    ) {
      list(
        status = "numerical_failure",
        solution = NULL,
        objective_value = NA_real_,
        solver = solver,
        raw_status = list(
          msg = list(
            symbol = "MOCK_FAILURE",
            message = "Mock numerical failure"
          )
        )
      )
    },
    .package = "rba"
  )

  expect_error(
    rba_frontier_minimum_risk(
      specification = specification,
      compiled = compiled,
      solver = "mock_qp"
    ),
    regexp = "could not be solved optimally",
    class = "rba_frontier_structural_failure"
  )
})


test_that("maximum-return builder dispatches sample to quadratic formulation", {
  fit <- make_frontier_fit()

  robustness <- make_frontier_robustness(
    fit
  )

  specification <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )$sample

  compiled <- make_frontier_compiled_constraints()

  problem <- rba_frontier_maximum_return_problem(
    specification = specification,
    compiled = compiled
  )

  expect_identical(
    problem$metadata$task,
    "maximum_decision_return"
  )

  expect_identical(
    problem$metadata$problem_type,
    "quadratic_program"
  )

  expect_s3_class(
    ROI::objective(problem$op),
    "Q_objective"
  )

  expect_null(
    problem$metadata$target
  )

  expect_false(
    any(
      problem$variables$role == "risk_auxiliary"
    )
  )
})


test_that("maximum-return builder dispatches Bayesian to quadratic formulation", {
  fit <- make_frontier_fit()

  robustness <- make_frontier_robustness(
    fit
  )

  specification <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )$bayesian

  compiled <- make_frontier_compiled_constraints()

  problem <- rba_frontier_maximum_return_problem(
    specification = specification,
    compiled = compiled
  )

  expect_identical(
    problem$metadata$task,
    "maximum_decision_return"
  )

  expect_identical(
    problem$metadata$problem_type,
    "quadratic_program"
  )

  expect_s3_class(
    ROI::objective(problem$op),
    "Q_objective"
  )

  expect_null(
    problem$metadata$target
  )
})


test_that("maximum-return builder dispatches robust to SOCP", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(
    fit
  )

  specification <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )$robust

  compiled <- make_frontier_compiled_constraints()

  problem <- rba_frontier_maximum_return_problem(
    specification = specification,
    compiled = compiled
  )

  expect_identical(
    problem$metadata$task,
    "maximum_decision_return"
  )

  expect_identical(
    problem$metadata$problem_type,
    "second_order_cone_program"
  )

  expect_null(
    problem$metadata$target
  )

  expect_identical(
    tail(
      problem$variables$role,
      1L
    ),
    "risk_auxiliary"
  )
})


test_that("maximum-return builder rejects invalid problem family", {
  specification <- list(
    model = "invalid",
    problem_family = "invalid"
  )

  compiled <- make_frontier_compiled_constraints()

  expect_error(
    rba_frontier_maximum_return_problem(
      specification = specification,
      compiled = compiled
    ),
    "invalid problem family"
  )
})

test_that("sample maximum-return re-evaluates optimized weights", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(
    fit
  )

  specification <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )$sample

  compiled <- make_frontier_compiled_constraints()

  expected_weights <- c(
    asset_a = 0.1,
    asset_b = 0.9
  )

  captured <- new.env(
    parent = emptyenv()
  )

  testthat::local_mocked_bindings(
    rba_solve_roi_problem = function(
    problem,
    solver,
    control = list()
    ) {
      captured$task <- problem$metadata$task
      captured$solver <- solver
      captured$control <- control

      result <- make_frontier_mock_roi_result(
        problem = problem,
        weights = expected_weights,
        solver = solver
      )

      result$objective_value <- 999

      result
    },
    .package = "rba"
  )

  actual <- rba_frontier_maximum_return(
    specification = specification,
    compiled = compiled,
    solver = "mock_lp",
    control = list(
      alpha = 1
    )
  )

  expected_evaluation <-
    rba_frontier_mean_variance_evaluation(
      specification = specification,
      weights = expected_weights
    )

  expect_identical(
    captured$task,
    "maximum_decision_return"
  )

  expect_identical(
    captured$solver,
    "mock_lp"
  )

  expect_identical(
    captured$control,
    list(
      alpha = 1
    )
  )

  expect_identical(
    actual$model,
    "sample"
  )

  expect_identical(
    actual$task,
    "maximum_decision_return"
  )

  expect_identical(
    actual$weights,
    expected_weights
  )

  expect_identical(
    actual$evaluation,
    expected_evaluation
  )

  expect_identical(
    actual$target_max,
    expected_evaluation$decision_return
  )

  expect_false(
    identical(
      actual$target_max,
      999
    )
  )
})

test_that("Bayesian maximum-return uses Bayesian economic evaluation", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(
    fit
  )

  specification <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )$bayesian

  compiled <- make_frontier_compiled_constraints()

  expected_weights <- c(
    asset_a = 0.2,
    asset_b = 0.8
  )

  testthat::local_mocked_bindings(
    rba_solve_roi_problem = function(
    problem,
    solver,
    control = list()
    ) {
      make_frontier_mock_roi_result(
        problem = problem,
        weights = expected_weights,
        solver = solver
      )
    },
    .package = "rba"
  )

  actual <- rba_frontier_maximum_return(
    specification = specification,
    compiled = compiled,
    solver = "mock_lp"
  )

  expected_evaluation <-
    rba_frontier_mean_variance_evaluation(
      specification = specification,
      weights = expected_weights
    )

  expect_identical(
    actual$weights,
    expected_weights
  )

  expect_identical(
    actual$evaluation,
    expected_evaluation
  )

  expect_identical(
    actual$target_max,
    expected_evaluation$decision_return
  )
})

test_that("robust maximum-return ignores risk auxiliary economically", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(
    fit
  )

  specification <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )$robust

  compiled <- make_frontier_compiled_constraints()

  expected_weights <- c(
    asset_a = 0.6,
    asset_b = 0.4
  )

  testthat::local_mocked_bindings(
    rba_solve_roi_problem = function(
    problem,
    solver,
    control = list()
    ) {
      result <- make_frontier_mock_roi_result(
        problem = problem,
        weights = expected_weights,
        solver = solver,
        risk_auxiliary = 1000000
      )

      result$objective_value <- 999

      result
    },
    .package = "rba"
  )

  actual <- rba_frontier_maximum_return(
    specification = specification,
    compiled = compiled,
    solver = "mock_socp",
    robustness = robustness
  )

  expected_evaluation <- rba_frontier_robust_evaluation(
    specification = specification,
    robustness = robustness,
    weights = expected_weights
  )

  expect_identical(
    actual$weights,
    expected_weights
  )

  expect_identical(
    actual$evaluation,
    expected_evaluation
  )

  expect_identical(
    actual$target_max,
    expected_evaluation$decision_return
  )

  expect_false(
    identical(
      actual$target_max,
      999
    )
  )

  expect_lt(
    abs(actual$target_max),
    1000000
  )
})

test_that("robust maximum-return requires robustness before solving", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(
    fit
  )

  specification <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )$robust

  compiled <- make_frontier_compiled_constraints()

  solver_called <- FALSE

  testthat::local_mocked_bindings(
    rba_solve_roi_problem = function(...) {
      solver_called <<- TRUE

      stop(
        "Solver should not have been called."
      )
    },
    .package = "rba"
  )

  expect_error(
    rba_frontier_maximum_return(
      specification = specification,
      compiled = compiled,
      solver = "mock_socp"
    ),
    "robustness.*required"
  )

  expect_false(
    solver_called
  )
})

test_that("unbounded maximum return has dedicated frontier error", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(
    fit
  )

  specification <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )$sample

  compiled <- make_frontier_compiled_constraints()

  testthat::local_mocked_bindings(
    rba_solve_roi_problem = function(
    problem,
    solver,
    control = list()
    ) {
      list(
        status = "unbounded",
        solution = NULL,
        objective_value = NA_real_,
        solver = solver,
        raw_status = list(
          msg = list(
            symbol = "MOCK_UNBOUNDED",
            message = "Mock unbounded solution"
          )
        )
      )
    },
    .package = "rba"
  )

  expect_error(
    rba_frontier_maximum_return(
      specification = specification,
      compiled = compiled,
      solver = "mock_lp"
    ),
    regexp = "maximum decision return.*unbounded",
    class = "rba_frontier_unbounded_return"
  )
})

test_that("non-optimal maximum return is a structural failure", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(
    fit
  )

  specification <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )$sample

  compiled <- make_frontier_compiled_constraints()

  testthat::local_mocked_bindings(
    rba_solve_roi_problem = function(
    problem,
    solver,
    control = list()
    ) {
      list(
        status = "numerical_failure",
        solution = NULL,
        objective_value = NA_real_,
        solver = solver,
        raw_status = list(
          msg = list(
            symbol = "MOCK_FAILURE",
            message = "Mock numerical failure"
          )
        )
      )
    },
    .package = "rba"
  )

  expect_error(
    rba_frontier_maximum_return(
      specification = specification,
      compiled = compiled,
      solver = "mock_lp"
    ),
    regexp = "could not be solved optimally",
    class = "rba_frontier_structural_failure"
  )
})


test_that("frontier target grid preserves exact endpoints", {
  targets <- rba_frontier_target_grid(
    target_start = 0.01,
    target_max = 0.08,
    n_points = 5L
  )

  expect_length(
    targets,
    5L
  )

  expect_identical(
    targets[[1L]],
    0.01
  )

  expect_identical(
    targets[[5L]],
    0.08
  )

  expect_equal(
    targets,
    seq(
      from = 0.01,
      to = 0.08,
      length.out = 5L
    ),
    tolerance = 0
  )
})


test_that("frontier target grid supports negative returns", {
  targets <- rba_frontier_target_grid(
    target_start = -0.05,
    target_max = 0.05,
    n_points = 3L
  )

  expect_identical(
    targets,
    c(
      -0.05,
      0,
      0.05
    )
  )
})


test_that("frontier target grid supports two points", {
  targets <- rba_frontier_target_grid(
    target_start = 0.02,
    target_max = 0.06,
    n_points = 2L
  )

  expect_identical(
    targets,
    c(
      0.02,
      0.06
    )
  )
})


test_that("degenerate frontier target grid has one point", {
  targets <- rba_frontier_target_grid(
    target_start = 0.04,
    target_max = 0.04,
    n_points = 25L
  )

  expect_identical(
    targets,
    0.04
  )

  expect_length(
    targets,
    1L
  )
})


test_that("frontier target grid rejects reversed range", {
  expect_error(
    rba_frontier_target_grid(
      target_start = 0.08,
      target_max = 0.04,
      n_points = 25L
    ),
    regexp = "internally inconsistent",
    class = "rba_frontier_inconsistent_range"
  )
})


test_that("frontier target grid does not silently reorder endpoints", {
  expect_error(
    rba_frontier_target_grid(
      target_start = 0.10,
      target_max = -0.10,
      n_points = 5L
    ),
    class = "rba_frontier_inconsistent_range"
  )
})


test_that("frontier target endpoints must be finite numeric scalars", {
  invalid <- list(
    NA_real_,
    Inf,
    -Inf,
    numeric(),
    c(0.01, 0.02),
    "0.05",
    TRUE
  )

  for (value in invalid) {
    expect_error(
      rba_frontier_target_grid(
        target_start = value,
        target_max = 0.10,
        n_points = 5L
      ),
      "target_start"
    )

    expect_error(
      rba_frontier_target_grid(
        target_start = 0.01,
        target_max = value,
        n_points = 5L
      ),
      "target_max"
    )
  }
})


test_that("frontier target grid delegates n_points validation", {
  expect_error(
    rba_frontier_target_grid(
      target_start = 0.01,
      target_max = 0.10,
      n_points = 1L
    ),
    "n_points"
  )

  expect_error(
    rba_frontier_target_grid(
      target_start = 0.01,
      target_max = 0.10,
      n_points = 2.5
    ),
    "n_points"
  )
})


test_that("frontier range combines structural endpoints", {
  minimum_risk <- list(
    model = "sample",
    task = "minimum_risk",
    target_start = 0.02
  )

  maximum_return <- list(
    model = "sample",
    task = "maximum_decision_return",
    target_max = 0.08
  )

  result <- rba_frontier_range(
    minimum_risk = minimum_risk,
    maximum_return = maximum_return,
    n_points = 4L
  )

  expect_identical(
    result$model,
    "sample"
  )

  expect_identical(
    result$target_start,
    0.02
  )

  expect_identical(
    result$target_max,
    0.08
  )

  expect_identical(
    result$targets,
    c(
      0.02,
      0.04,
      0.06,
      0.08
    )
  )

  expect_identical(
    result$n_points_requested,
    4L
  )

  expect_identical(
    result$n_points_effective,
    4L
  )

  expect_false(
    result$is_degenerate
  )
})


test_that("frontier range identifies degenerate frontier", {
  minimum_risk <- list(
    model = "robust",
    task = "minimum_risk",
    target_start = 0.03
  )

  maximum_return <- list(
    model = "robust",
    task = "maximum_decision_return",
    target_max = 0.03
  )

  result <- rba_frontier_range(
    minimum_risk = minimum_risk,
    maximum_return = maximum_return,
    n_points = 25L
  )

  expect_identical(
    result$targets,
    0.03
  )

  expect_identical(
    result$n_points_requested,
    25L
  )

  expect_identical(
    result$n_points_effective,
    1L
  )

  expect_true(
    result$is_degenerate
  )
})


test_that("frontier range rejects results from different models", {
  minimum_risk <- list(
    model = "sample",
    task = "minimum_risk",
    target_start = 0.02
  )

  maximum_return <- list(
    model = "bayesian",
    task = "maximum_decision_return",
    target_max = 0.08
  )

  expect_error(
    rba_frontier_range(
      minimum_risk = minimum_risk,
      maximum_return = maximum_return,
      n_points = 5L
    ),
    "different models"
  )
})


test_that("frontier range validates result tasks", {
  minimum_risk <- list(
    model = "sample",
    task = "wrong_task",
    target_start = 0.02
  )

  maximum_return <- list(
    model = "sample",
    task = "maximum_decision_return",
    target_max = 0.08
  )

  expect_error(
    rba_frontier_range(
      minimum_risk = minimum_risk,
      maximum_return = maximum_return,
      n_points = 5L
    ),
    "minimum-risk result"
  )

  minimum_risk$task <- "minimum_risk"
  maximum_return$task <- "wrong_task"

  expect_error(
    rba_frontier_range(
      minimum_risk = minimum_risk,
      maximum_return = maximum_return,
      n_points = 5L
    ),
    "maximum-return result"
  )
})

make_frontier_point_mock_problem <- function(
    assets,
    has_risk_auxiliary = FALSE
) {
  variables <- data.frame(
    index = seq_along(assets),
    role = rep(
      "weight",
      length(assets)
    ),
    asset = assets,
    stringsAsFactors = FALSE
  )

  if (has_risk_auxiliary) {
    risk_variable <- data.frame(
      index = length(assets) + 1L,
      role = "risk_auxiliary",
      asset = NA_character_,
      stringsAsFactors = FALSE
    )

    variables <- rbind(
      variables,
      risk_variable
    )

    rownames(variables) <- NULL
  }

  list(
    variables = variables
  )
}


make_frontier_point_mock_result <- function(
    status,
    solution,
    solver = "mock_solver",
    raw_status = NULL,
    objective_value = NA_real_
) {
  list(
    status = status,
    solution = solution,
    objective_value = objective_value,
    solver = solver,
    raw_status = raw_status,
    raw_message = NULL,
    raw = NULL
  )
}

test_that("sample frontier point uses the requested target and economic metrics", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(fit)
  compiled <- make_frontier_compiled_constraints()

  specification <- rba_frontier_specifications(
    fit,
    robustness
  )$sample

  assets <- names(
    specification$expected_returns
  )

  weights <- stats::setNames(
    c(0.35, 0.65),
    assets
  )

  target <- 0.0123456789

  problem <- make_frontier_point_mock_problem(
    assets = assets
  )

  observed <- new.env(
    parent = emptyenv()
  )

  testthat::local_mocked_bindings(
    rba_build_roi_mean_variance_problem = function(
    compiled,
    expected_returns,
    covariance,
    target = NULL
    ) {
      observed$compiled <- compiled
      observed$expected_returns <- expected_returns
      observed$covariance <- covariance
      observed$target <- target

      problem
    },
    rba_solve_roi_problem = function(
    problem,
    solver,
    control = list()
    ) {
      make_frontier_point_mock_result(
        status = "optimal",
        solution = unname(weights),
        solver = solver,
        raw_status = "mock_optimal",
        objective_value = 1e100
      )
    },
    .package = "rba"
  )

  result <- rba_frontier_point(
    specification = specification,
    compiled = compiled,
    target = target,
    solver = "mock_solver"
  )

  expected_return <- sum(
    weights * specification$expected_returns
  )

  expected_variance <- drop(
    crossprod(
      weights,
      specification$covariance %*% weights
    )
  )

  expect_identical(
    observed$target,
    target
  )

  expect_identical(
    observed$expected_returns,
    specification$expected_returns
  )

  expect_identical(
    observed$covariance,
    specification$covariance
  )

  expect_identical(
    result$model,
    "sample"
  )

  expect_identical(
    result$task,
    "frontier_point"
  )

  expect_identical(
    result$target,
    target
  )

  expect_identical(
    result$weights,
    weights
  )

  expect_equal(
    result$evaluation$decision_return,
    expected_return
  )

  expect_equal(
    result$evaluation$decision_variance,
    expected_variance
  )

  expect_equal(
    result$evaluation$decision_volatility,
    sqrt(expected_variance)
  )

  expect_true(
    all(
      is.na(
        c(
          result$evaluation$nominal_return,
          result$evaluation$nominal_variance,
          result$evaluation$nominal_volatility
        )
      )
    )
  )

  expect_identical(
    result$status,
    "optimal"
  )

  expect_identical(
    names(result$weights),
    assets
  )
})


test_that("Bayesian frontier point uses posterior modal covariance", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(fit)
  compiled <- make_frontier_compiled_constraints()

  specification <- rba_frontier_specifications(
    fit,
    robustness
  )$bayesian

  assets <- names(
    specification$expected_returns
  )

  weights <- stats::setNames(
    c(0.40, 0.60),
    assets
  )

  target <- 0.015

  problem <- make_frontier_point_mock_problem(
    assets = assets
  )

  observed <- new.env(
    parent = emptyenv()
  )

  testthat::local_mocked_bindings(
    rba_build_roi_mean_variance_problem = function(
    compiled,
    expected_returns,
    covariance,
    target = NULL
    ) {
      observed$covariance <- covariance
      observed$target <- target

      problem
    },
    rba_solve_roi_problem = function(
    problem,
    solver,
    control = list()
    ) {
      make_frontier_point_mock_result(
        status = "optimal",
        solution = unname(weights),
        solver = solver,
        raw_status = "mock_optimal",
        objective_value = 1e100
      )
    },
    .package = "rba"
  )

  result <- rba_frontier_point(
    specification = specification,
    compiled = compiled,
    target = target,
    solver = "mock_solver"
  )

  expected_covariance <- rba_frontier_bayesian_covariance(
    fit
  )

  expected_variance <- drop(
    crossprod(
      weights,
      expected_covariance %*% weights
    )
  )

  expect_identical(
    observed$target,
    target
  )

  expect_equal(
    observed$covariance,
    expected_covariance
  )

  expect_false(
    identical(
      observed$covariance,
      fit$posterior$covariance
    )
  )

  expect_equal(
    result$evaluation$decision_return,
    sum(weights * fit$posterior$mean)
  )

  expect_equal(
    result$evaluation$decision_variance,
    expected_variance
  )

  expect_equal(
    result$evaluation$decision_volatility,
    sqrt(expected_variance)
  )

  expect_identical(
    names(result$weights),
    assets
  )
})


test_that("robust frontier point is re-evaluated through rba_worst_case()", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(fit)
  compiled <- make_frontier_compiled_constraints()

  specification <- rba_frontier_specifications(
    fit,
    robustness
  )$robust

  assets <- names(
    robustness$mean$center
  )

  weights <- stats::setNames(
    c(0.45, 0.55),
    assets
  )

  target <- 0.01

  problem <- make_frontier_point_mock_problem(
    assets = assets,
    has_risk_auxiliary = TRUE
  )

  observed <- new.env(
    parent = emptyenv()
  )

  testthat::local_mocked_bindings(
    rba_build_roi_robust_problem = function(
    compiled,
    mean_center,
    mean_dispersion,
    mean_radius,
    target = NULL
    ) {
      observed$mean_center <- mean_center
      observed$mean_dispersion <- mean_dispersion
      observed$mean_radius <- mean_radius
      observed$target <- target

      problem
    },
    rba_solve_roi_problem = function(
    problem,
    solver,
    control = list()
    ) {
      make_frontier_point_mock_result(
        status = "optimal",
        solution = c(
          unname(weights),
          1e12
        ),
        solver = solver,
        raw_status = "mock_optimal",
        objective_value = -1e100
      )
    },
    .package = "rba"
  )

  result <- rba_frontier_point(
    specification = specification,
    compiled = compiled,
    target = target,
    solver = "mock_solver",
    robustness = robustness
  )

  worst_case <- rba_worst_case(
    robustness,
    weights
  )

  expect_identical(
    observed$target,
    target
  )

  expect_identical(
    observed$mean_center,
    specification$mean_center
  )

  expect_identical(
    observed$mean_dispersion,
    specification$mean_dispersion
  )

  expect_identical(
    observed$mean_radius,
    specification$mean_radius
  )

  expect_identical(
    result$weights,
    weights
  )

  expect_equal(
    result$evaluation$decision_return,
    worst_case$mean$worst_case_value
  )

  expect_equal(
    result$evaluation$decision_variance,
    worst_case$covariance$worst_case_value
  )

  expect_equal(
    result$evaluation$decision_volatility,
    sqrt(
      worst_case$covariance$worst_case_value
    )
  )

  expect_equal(
    result$evaluation$nominal_return,
    worst_case$mean$center_value
  )

  expect_equal(
    result$evaluation$nominal_variance,
    worst_case$covariance$center_value
  )

  expect_equal(
    result$evaluation$nominal_volatility,
    sqrt(
      worst_case$covariance$center_value
    )
  )
})


test_that("robust frontier point requires robustness before solving", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(fit)
  compiled <- make_frontier_compiled_constraints()

  specification <- rba_frontier_specifications(
    fit,
    robustness
  )$robust

  assets <- names(
    robustness$mean$center
  )

  problem <- make_frontier_point_mock_problem(
    assets = assets,
    has_risk_auxiliary = TRUE
  )

  observed <- new.env(
    parent = emptyenv()
  )

  observed$solver_called <- FALSE

  testthat::local_mocked_bindings(
    rba_build_roi_robust_problem = function(...) {
      problem
    },
    rba_solve_roi_problem = function(...) {
      observed$solver_called <- TRUE

      stop(
        "solver should not be called"
      )
    },
    .package = "rba"
  )

  expect_error(
    rba_frontier_point(
      specification = specification,
      compiled = compiled,
      target = 0.01,
      solver = "mock_solver",
      robustness = NULL
    ),
    "robustness"
  )

  expect_false(
    observed$solver_called
  )
})


test_that("frontier point requires a finite numeric scalar target", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(fit)
  compiled <- make_frontier_compiled_constraints()

  specification <- rba_frontier_specifications(
    fit,
    robustness
  )$sample

  expect_error(
    rba_frontier_point(
      specification,
      compiled,
      target = NA_real_,
      solver = "mock_solver"
    ),
    "single finite numeric value"
  )

  expect_error(
    rba_frontier_point(
      specification,
      compiled,
      target = Inf,
      solver = "mock_solver"
    ),
    "single finite numeric value"
  )

  expect_error(
    rba_frontier_point(
      specification,
      compiled,
      target = c(0.01, 0.02),
      solver = "mock_solver"
    ),
    "single finite numeric value"
  )

  expect_error(
    rba_frontier_point(
      specification,
      compiled,
      target = "0.01",
      solver = "mock_solver"
    ),
    "single finite numeric value"
  )
})


test_that("infeasible frontier point is preserved without using a primal", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(fit)
  compiled <- make_frontier_compiled_constraints()

  specification <- rba_frontier_specifications(
    fit,
    robustness
  )$sample

  assets <- names(
    specification$expected_returns
  )

  target <- 0.025

  problem <- make_frontier_point_mock_problem(
    assets = assets
  )

  raw_status <- list(
    msg = list(
      symbol = "MOCK_INFEASIBLE"
    )
  )

  testthat::local_mocked_bindings(
    rba_build_roi_mean_variance_problem = function(...) {
      problem
    },
    rba_solve_roi_problem = function(...) {
      make_frontier_point_mock_result(
        status = "infeasible",
        solution = rep(
          999,
          length(assets)
        ),
        solver = "mock_solver",
        raw_status = raw_status
      )
    },
    rba_extract_roi_weights = function(...) {
      stop(
        "weights must not be extracted"
      )
    },
    .package = "rba"
  )

  result <- rba_frontier_point(
    specification = specification,
    compiled = compiled,
    target = target,
    solver = "mock_solver"
  )

  expect_identical(
    result$target,
    target
  )

  expect_identical(
    result$status,
    "infeasible"
  )

  expect_identical(
    result$raw_status,
    raw_status
  )

  expect_identical(
    names(result$weights),
    assets
  )

  expect_true(
    all(is.na(result$weights))
  )

  expect_true(
    all(
      vapply(
        result$evaluation,
        is.na,
        logical(1)
      )
    )
  )
})


test_that("numerical failure frontier point is preserved without a primal", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(fit)
  compiled <- make_frontier_compiled_constraints()

  specification <- rba_frontier_specifications(
    fit,
    robustness
  )$sample

  assets <- names(
    specification$expected_returns
  )

  target <- 0.03

  problem <- make_frontier_point_mock_problem(
    assets = assets
  )

  raw_status <- list(
    msg = list(
      symbol = "MOCK_NUMERICAL_FAILURE"
    )
  )

  testthat::local_mocked_bindings(
    rba_build_roi_mean_variance_problem = function(...) {
      problem
    },
    rba_solve_roi_problem = function(...) {
      make_frontier_point_mock_result(
        status = "numerical_failure",
        solution = rep(
          -999,
          length(assets)
        ),
        solver = "mock_solver",
        raw_status = raw_status
      )
    },
    rba_extract_roi_weights = function(...) {
      stop(
        "weights must not be extracted"
      )
    },
    .package = "rba"
  )

  result <- rba_frontier_point(
    specification = specification,
    compiled = compiled,
    target = target,
    solver = "mock_solver"
  )

  expect_identical(
    result$status,
    "numerical_failure"
  )

  expect_identical(
    result$target,
    target
  )

  expect_identical(
    result$raw_status,
    raw_status
  )

  expect_identical(
    names(result$weights),
    assets
  )

  expect_true(
    all(is.na(result$weights))
  )

  expect_true(
    all(
      vapply(
        result$evaluation,
        is.na,
        logical(1)
      )
    )
  )
})

make_frontier_model_evaluation <- function(
    decision_return,
    decision_variance = 0.01,
    nominal_return = NA_real_,
    nominal_variance = NA_real_
) {
  list(
    decision_return = decision_return,
    decision_variance = decision_variance,
    decision_volatility = sqrt(decision_variance),
    nominal_return = nominal_return,
    nominal_variance = nominal_variance,
    nominal_volatility = if (is.na(nominal_variance)) {
      NA_real_
    } else {
      sqrt(nominal_variance)
    }
  )
}


make_frontier_model_minimum_risk <- function(
    model,
    target_start,
    weights,
    solver = "mock_solver"
) {
  list(
    model = model,
    task = "minimum_risk",
    target_start = target_start,
    weights = weights,
    evaluation = make_frontier_model_evaluation(
      decision_return = target_start
    ),
    status = "optimal",
    raw_status = "mock_minimum_risk",
    solver = solver
  )
}


make_frontier_model_maximum_return <- function(
    model,
    target_max,
    weights,
    solver = "mock_solver"
) {
  list(
    model = model,
    task = "maximum_decision_return",
    target_max = target_max,
    weights = weights,
    evaluation = make_frontier_model_evaluation(
      decision_return = target_max
    ),
    status = "optimal",
    raw_status = "mock_maximum_return",
    solver = solver
  )
}

test_that("frontier model reuses minimum-risk portfolio as first point", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(fit)
  compiled <- make_frontier_compiled_constraints()

  specification <- rba_frontier_specifications(
    fit,
    robustness
  )$sample

  assets <- names(
    specification$expected_returns
  )

  minimum_weights <- stats::setNames(
    c(0.70, 0.30),
    assets
  )

  maximum_weights <- stats::setNames(
    c(0.10, 0.90),
    assets
  )

  minimum_risk <- make_frontier_model_minimum_risk(
    model = "sample",
    target_start = 0.01,
    weights = minimum_weights
  )

  maximum_return <- make_frontier_model_maximum_return(
    model = "sample",
    target_max = 0.04,
    weights = maximum_weights
  )

  observed <- new.env(
    parent = emptyenv()
  )

  observed$targets <- numeric()

  testthat::local_mocked_bindings(
    rba_frontier_minimum_risk = function(...) {
      minimum_risk
    },
    rba_frontier_maximum_return = function(...) {
      maximum_return
    },
    rba_frontier_point = function(
    specification,
    compiled,
    target,
    solver,
    control = list(),
    robustness = NULL
    ) {
      observed$targets <- c(
        observed$targets,
        target
      )

      list(
        model = specification$model,
        task = "frontier_point",
        target = target,
        weights = stats::setNames(
          c(0.50, 0.50),
          assets
        ),
        evaluation = make_frontier_model_evaluation(
          decision_return = target
        ),
        status = "optimal",
        raw_status = "mock_point",
        solver = solver
      )
    },
    .package = "rba"
  )

  result <- rba_frontier_model(
    specification = specification,
    compiled = compiled,
    n_points = 4L,
    solver = "mock_solver"
  )

  expected_targets <- seq(
    0.01,
    0.04,
    length.out = 4L
  )

  expect_length(
    result$points,
    4L
  )

  expect_identical(
    result$points[[1L]]$weights,
    minimum_weights
  )

  expect_identical(
    result$points[[1L]]$target,
    0.01
  )

  expect_equal(
    observed$targets,
    expected_targets[-1L]
  )

  expect_false(
    0.01 %in% observed$targets
  )
})


test_that("frontier model solves the maximum target as a frontier point", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(fit)
  compiled <- make_frontier_compiled_constraints()

  specification <- rba_frontier_specifications(
    fit,
    robustness
  )$sample

  assets <- names(
    specification$expected_returns
  )

  minimum_weights <- stats::setNames(
    c(0.75, 0.25),
    assets
  )

  maximum_weights <- stats::setNames(
    c(0.00, 1.00),
    assets
  )

  efficient_maximum_weights <- stats::setNames(
    c(0.20, 0.80),
    assets
  )

  minimum_risk <- make_frontier_model_minimum_risk(
    model = "sample",
    target_start = 0.01,
    weights = minimum_weights
  )

  maximum_return <- make_frontier_model_maximum_return(
    model = "sample",
    target_max = 0.04,
    weights = maximum_weights
  )

  testthat::local_mocked_bindings(
    rba_frontier_minimum_risk = function(...) {
      minimum_risk
    },
    rba_frontier_maximum_return = function(...) {
      maximum_return
    },
    rba_frontier_point = function(
    specification,
    compiled,
    target,
    solver,
    control = list(),
    robustness = NULL
    ) {
      weights <- if (identical(target, 0.04)) {
        efficient_maximum_weights
      } else {
        stats::setNames(
          c(0.50, 0.50),
          assets
        )
      }

      list(
        model = specification$model,
        task = "frontier_point",
        target = target,
        weights = weights,
        evaluation = make_frontier_model_evaluation(
          decision_return = target
        ),
        status = "optimal",
        raw_status = "mock_point",
        solver = solver
      )
    },
    .package = "rba"
  )

  result <- rba_frontier_model(
    specification = specification,
    compiled = compiled,
    n_points = 4L,
    solver = "mock_solver"
  )

  last_point <- result$points[[4L]]

  expect_identical(
    last_point$target,
    0.04
  )

  expect_identical(
    last_point$weights,
    efficient_maximum_weights
  )

  expect_false(
    identical(
      last_point$weights,
      maximum_weights
    )
  )

  expect_identical(
    result$maximum_return$weights,
    maximum_weights
  )
})


test_that("degenerate frontier contains only the minimum-risk point", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(fit)
  compiled <- make_frontier_compiled_constraints()

  specification <- rba_frontier_specifications(
    fit,
    robustness
  )$sample

  assets <- names(
    specification$expected_returns
  )

  weights <- stats::setNames(
    c(0.60, 0.40),
    assets
  )

  minimum_risk <- make_frontier_model_minimum_risk(
    model = "sample",
    target_start = 0.02,
    weights = weights
  )

  maximum_return <- make_frontier_model_maximum_return(
    model = "sample",
    target_max = 0.02,
    weights = weights
  )

  observed <- new.env(
    parent = emptyenv()
  )

  observed$point_called <- FALSE

  testthat::local_mocked_bindings(
    rba_frontier_minimum_risk = function(...) {
      minimum_risk
    },
    rba_frontier_maximum_return = function(...) {
      maximum_return
    },
    rba_frontier_point = function(...) {
      observed$point_called <- TRUE

      stop(
        "frontier point must not be solved"
      )
    },
    .package = "rba"
  )

  result <- rba_frontier_model(
    specification = specification,
    compiled = compiled,
    n_points = 25L,
    solver = "mock_solver"
  )

  expect_true(
    result$range$is_degenerate
  )

  expect_identical(
    result$range$n_points_requested,
    25L
  )

  expect_identical(
    result$range$n_points_effective,
    1L
  )

  expect_length(
    result$points,
    1L
  )

  expect_identical(
    result$points[[1L]]$weights,
    weights
  )

  expect_identical(
    result$points[[1L]]$target,
    0.02
  )

  expect_false(
    observed$point_called
  )
})


test_that("frontier model preserves non-optimal intermediate points", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(fit)
  compiled <- make_frontier_compiled_constraints()

  specification <- rba_frontier_specifications(
    fit,
    robustness
  )$sample

  assets <- names(
    specification$expected_returns
  )

  minimum_weights <- stats::setNames(
    c(0.65, 0.35),
    assets
  )

  minimum_risk <- make_frontier_model_minimum_risk(
    model = "sample",
    target_start = 0.01,
    weights = minimum_weights
  )

  maximum_return <- make_frontier_model_maximum_return(
    model = "sample",
    target_max = 0.03,
    weights = stats::setNames(
      c(0.10, 0.90),
      assets
    )
  )

  testthat::local_mocked_bindings(
    rba_frontier_minimum_risk = function(...) {
      minimum_risk
    },
    rba_frontier_maximum_return = function(...) {
      maximum_return
    },
    rba_frontier_point = function(
    specification,
    compiled,
    target,
    solver,
    control = list(),
    robustness = NULL
    ) {
      if (target < 0.03) {
        return(
          list(
            model = specification$model,
            task = "frontier_point",
            target = target,
            weights = stats::setNames(
              rep(NA_real_, length(assets)),
              assets
            ),
            evaluation = rba_frontier_missing_evaluation(),
            status = "numerical_failure",
            raw_status = "mock_failure",
            solver = solver
          )
        )
      }

      list(
        model = specification$model,
        task = "frontier_point",
        target = target,
        weights = stats::setNames(
          c(0.25, 0.75),
          assets
        ),
        evaluation = make_frontier_model_evaluation(
          decision_return = target
        ),
        status = "optimal",
        raw_status = "mock_optimal",
        solver = solver
      )
    },
    .package = "rba"
  )

  result <- rba_frontier_model(
    specification = specification,
    compiled = compiled,
    n_points = 3L,
    solver = "mock_solver"
  )

  expect_length(
    result$points,
    3L
  )

  expect_identical(
    result$points[[2L]]$status,
    "numerical_failure"
  )

  expect_true(
    all(is.na(result$points[[2L]]$weights))
  )

  expect_identical(
    result$points[[3L]]$status,
    "optimal"
  )
})


test_that("frontier model forwards solver and control consistently", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(fit)
  compiled <- make_frontier_compiled_constraints()

  specification <- rba_frontier_specifications(
    fit,
    robustness
  )$sample

  assets <- names(
    specification$expected_returns
  )

  minimum_risk <- make_frontier_model_minimum_risk(
    model = "sample",
    target_start = 0.01,
    weights = stats::setNames(
      c(0.60, 0.40),
      assets
    )
  )

  maximum_return <- make_frontier_model_maximum_return(
    model = "sample",
    target_max = 0.02,
    weights = stats::setNames(
      c(0.20, 0.80),
      assets
    )
  )

  control <- list(
    alpha = 123
  )

  observed <- new.env(
    parent = emptyenv()
  )

  observed$minimum_solver <- NULL
  observed$minimum_control <- NULL
  observed$maximum_solver <- NULL
  observed$maximum_control <- NULL
  observed$point_solver <- NULL
  observed$point_control <- NULL

  testthat::local_mocked_bindings(
    rba_frontier_minimum_risk = function(
    specification,
    compiled,
    solver,
    control = list(),
    robustness = NULL
    ) {
      observed$minimum_solver <- solver
      observed$minimum_control <- control

      minimum_risk
    },
    rba_frontier_maximum_return = function(
    specification,
    compiled,
    solver,
    control = list(),
    robustness = NULL
    ) {
      observed$maximum_solver <- solver
      observed$maximum_control <- control

      maximum_return
    },
    rba_frontier_point = function(
    specification,
    compiled,
    target,
    solver,
    control = list(),
    robustness = NULL
    ) {
      observed$point_solver <- solver
      observed$point_control <- control

      list(
        model = specification$model,
        task = "frontier_point",
        target = target,
        weights = stats::setNames(
          c(0.40, 0.60),
          assets
        ),
        evaluation = make_frontier_model_evaluation(
          decision_return = target
        ),
        status = "optimal",
        raw_status = "mock_point",
        solver = solver
      )
    },
    .package = "rba"
  )

  result <- rba_frontier_model(
    specification = specification,
    compiled = compiled,
    n_points = 2L,
    solver = "mock_solver",
    control = control
  )

  expect_identical(
    observed$minimum_solver,
    "mock_solver"
  )

  expect_identical(
    observed$minimum_control,
    control
  )

  expect_identical(
    observed$maximum_solver,
    "mock_solver"
  )

  expect_identical(
    observed$maximum_control,
    control
  )

  expect_identical(
    observed$point_solver,
    "mock_solver"
  )

  expect_identical(
    observed$point_control,
    control
  )

  expect_identical(
    result$solver,
    "mock_solver"
  )

  expect_identical(
    result$control,
    control
  )
})


test_that("robust frontier requires robustness before structural solves", {
  fit <- make_frontier_fit()
  robustness <- make_frontier_robustness(fit)
  compiled <- make_frontier_compiled_constraints()

  specification <- rba_frontier_specifications(
    fit,
    robustness
  )$robust

  observed <- new.env(
    parent = emptyenv()
  )

  observed$minimum_called <- FALSE

  testthat::local_mocked_bindings(
    rba_frontier_minimum_risk = function(...) {
      observed$minimum_called <- TRUE

      stop(
        "minimum-risk solve must not be called"
      )
    },
    .package = "rba"
  )

  expect_error(
    rba_frontier_model(
      specification = specification,
      compiled = compiled,
      n_points = 5L,
      solver = "mock_solver",
      robustness = NULL
    ),
    "robustness"
  )

  expect_false(
    observed$minimum_called
  )
})

make_frontier_tidy_model_result <- function(
    model = "robust",
    assets = c("asset_a", "asset_b")
) {
  first_raw_status <- list(
    code = "mock_optimal"
  )

  second_raw_status <- list(
    code = "mock_failure"
  )

  first_point <- list(
    model = model,
    task = "frontier_point",
    target = 0.01,
    weights = stats::setNames(
      c(0.40, 0.60),
      assets
    ),
    evaluation = make_frontier_model_evaluation(
      decision_return = 0.011,
      decision_variance = 0.020,
      nominal_return = 0.015,
      nominal_variance = 0.018
    ),
    status = "optimal",
    raw_status = first_raw_status,
    solver = "mock_solver"
  )

  second_point <- list(
    model = model,
    task = "frontier_point",
    target = 0.02,
    weights = stats::setNames(
      rep(
        NA_real_,
        length(assets)
      ),
      assets
    ),
    evaluation = rba_frontier_missing_evaluation(),
    status = "numerical_failure",
    raw_status = second_raw_status,
    solver = "mock_solver"
  )

  list(
    model = model,
    points = list(
      first_point,
      second_point
    )
  )
}

test_that("frontier model points table has the public tidy schema", {
  frontier_model <- make_frontier_tidy_model_result()

  result <- rba_frontier_model_points_table(
    frontier_model
  )

  expect_s3_class(
    result,
    "tbl_df"
  )

  expect_named(
    result,
    c(
      "model",
      "point",
      "target",
      "decision_return",
      "decision_variance",
      "decision_volatility",
      "nominal_return",
      "nominal_variance",
      "nominal_volatility",
      "status",
      "raw_status"
    )
  )

  expect_equal(
    nrow(result),
    2L
  )

  expect_identical(
    result$model,
    c(
      "robust",
      "robust"
    )
  )

  expect_identical(
    result$point,
    1:2
  )

  expect_identical(
    result$target,
    c(
      0.01,
      0.02
    )
  )

  expect_identical(
    result$status,
    c(
      "optimal",
      "numerical_failure"
    )
  )
})

test_that("frontier model points table preserves economic evaluations", {
  frontier_model <- make_frontier_tidy_model_result()

  result <- rba_frontier_model_points_table(
    frontier_model
  )

  expect_equal(
    result$decision_return[[1L]],
    0.011
  )

  expect_equal(
    result$decision_variance[[1L]],
    0.020
  )

  expect_equal(
    result$decision_volatility[[1L]],
    sqrt(0.020)
  )

  expect_equal(
    result$nominal_return[[1L]],
    0.015
  )

  expect_equal(
    result$nominal_variance[[1L]],
    0.018
  )

  expect_equal(
    result$nominal_volatility[[1L]],
    sqrt(0.018)
  )

  expect_true(
    all(
      is.na(
        unlist(
          result[
            2L,
            c(
              "decision_return",
              "decision_variance",
              "decision_volatility",
              "nominal_return",
              "nominal_variance",
              "nominal_volatility"
            )
          ],
          use.names = FALSE
        )
      )
    )
  )
})

test_that("frontier model points table preserves raw solver statuses", {
  frontier_model <- make_frontier_tidy_model_result()

  result <- rba_frontier_model_points_table(
    frontier_model
  )

  expect_true(
    is.list(result$raw_status)
  )

  expect_identical(
    result$raw_status[[1L]],
    list(
      code = "mock_optimal"
    )
  )

  expect_identical(
    result$raw_status[[2L]],
    list(
      code = "mock_failure"
    )
  )
})

test_that("frontier model weights table is long and point-major", {
  assets <- c(
    "asset_a",
    "asset_b"
  )

  frontier_model <- make_frontier_tidy_model_result(
    assets = assets
  )

  result <- rba_frontier_model_weights_table(
    frontier_model
  )

  expect_s3_class(
    result,
    "tbl_df"
  )

  expect_named(
    result,
    c(
      "model",
      "point",
      "asset",
      "weight"
    )
  )

  expect_equal(
    nrow(result),
    4L
  )

  expect_identical(
    result$model,
    rep(
      "robust",
      4L
    )
  )

  expect_identical(
    result$point,
    c(
      1L,
      1L,
      2L,
      2L
    )
  )

  expect_identical(
    result$asset,
    c(
      "asset_a",
      "asset_b",
      "asset_a",
      "asset_b"
    )
  )

  expect_equal(
    result$weight,
    c(
      0.40,
      0.60,
      NA_real_,
      NA_real_
    )
  )
})

test_that("frontier model tables reject changed asset order", {
  frontier_model <- make_frontier_tidy_model_result()

  frontier_model$points[[2L]]$weights <- stats::setNames(
    c(
      NA_real_,
      NA_real_
    ),
    c(
      "asset_b",
      "asset_a"
    )
  )

  expect_error(
    rba_frontier_model_points_table(
      frontier_model
    ),
    "same asset identity and order"
  )

  expect_error(
    rba_frontier_model_weights_table(
      frontier_model
    ),
    "same asset identity and order"
  )
})

test_that("frontier model points table rejects mixed models", {
  frontier_model <- make_frontier_tidy_model_result()

  frontier_model$points[[2L]]$model <- "sample"

  expect_error(
    rba_frontier_model_points_table(
      frontier_model
    ),
    "must belong to model"
  )
})

test_that("degenerate frontier tables retain their natural dimensions", {
  frontier_model <- make_frontier_tidy_model_result()

  frontier_model$points <- frontier_model$points[1L]

  points <- rba_frontier_model_points_table(
    frontier_model
  )

  weights <- rba_frontier_model_weights_table(
    frontier_model
  )

  expect_equal(
    nrow(points),
    1L
  )

  expect_identical(
    points$point,
    1L
  )

  expect_equal(
    nrow(weights),
    2L
  )

  expect_identical(
    weights$point,
    c(
      1L,
      1L
    )
  )

  expect_identical(
    weights$asset,
    c(
      "asset_a",
      "asset_b"
    )
  )
})
