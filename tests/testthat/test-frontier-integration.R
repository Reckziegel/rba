suppress_frontier_osqp_deprecation <- function(expr) {
  withCallingHandlers(
    expr,
    warning = function(cnd) {
      message <- conditionMessage(cnd)

      is_known_deprecation <- grepl(
        "Using `model$Solve()` is deprecated",
        message,
        fixed = TRUE
      ) &&
        grepl(
          "Use `model@Solve()` instead",
          message,
          fixed = TRUE
        )

      if (is_known_deprecation) {
        invokeRestart("muffleWarning")
      }
    }
  )
}


skip_if_frontier_solver_unavailable <- function(
    package,
    solver
) {
  testthat::skip_if_not_installed(
    package
  )

  available <- ROI::ROI_require_solver(
    solver,
    warn = -1L
  )

  testthat::skip_if(
    !isTRUE(available),
    paste0(
      "ROI solver '",
      solver,
      "' is not available."
    )
  )
}


skip_if_frontier_integration_unavailable <- function() {
  skip_if_frontier_solver_unavailable(
    package = "ROI.plugin.osqp",
    solver = "osqp"
  )

  skip_if_frontier_solver_unavailable(
    package = "ROI.plugin.ecos",
    solver = "ecos"
  )
}


make_frontier_integration_fixture <- function(
    turnover = FALSE
) {
  asset_names <- c(
    "asset_a",
    "asset_b"
  )

  sample_mean <- c(
    asset_a = 0.04,
    asset_b = 0.08
  )

  sample_covariance <- diag(
    c(
      0.04,
      0.09
    )
  )

  dimnames(sample_covariance) <- list(
    asset_names,
    asset_names
  )

  deviation_a <- sqrt(0.08)
  deviation_b <- sqrt(0.18)

  returns <- matrix(
    c(
      0.04 + deviation_a, 0.08,
      0.04 - deviation_a, 0.08,
      0.04 + deviation_a, 0.08,
      0.04 - deviation_a, 0.08,
      0.04, 0.08 + deviation_b,
      0.04, 0.08 - deviation_b,
      0.04, 0.08 + deviation_b,
      0.04, 0.08 - deviation_b
    ),
    ncol = 2L,
    byrow = TRUE,
    dimnames = list(
      NULL,
      asset_names
    )
  )

  prior <- rba_prior(
    mean = sample_mean,
    covariance = sample_covariance,
    mean_weight = 0.5,
    covariance_weight = 0.5
  )

  fit <- rba_fit(
    returns = returns,
    prior = prior
  )

  robustness <- rba_robustness(
    fit = fit,
    mean_level = 0.50,
    covariance_level = 0.10
  )

  if (turnover) {
    reference_weights <- c(
      asset_a = 0.55,
      asset_b = 0.45
    )

    constraints <- rba_constraints(
      assets = asset_names,
      fully_invested = TRUE,
      long_only = TRUE,
      reference_weights = reference_weights,
      turnover_limit = 0.10
    )
  } else {
    reference_weights <- NULL

    constraints <- rba_constraints(
      assets = asset_names,
      fully_invested = TRUE,
      long_only = TRUE
    )
  }

  list(
    assets = asset_names,
    sample_mean = sample_mean,
    sample_covariance = sample_covariance,
    fit = fit,
    robustness = robustness,
    constraints = constraints,
    reference_weights = reference_weights
  )
}


solve_frontier_integration_fixture <- function(
    fixture,
    n_points = 5L
) {
  suppress_frontier_osqp_deprecation(
    rba_frontier(
      fit = fixture$fit,
      constraints = fixture$constraints,
      robustness = fixture$robustness,
      n_points = n_points,
      solvers = c(
        mean_variance = "osqp",
        robust = "ecos"
      ),
      control = list(
        mean_variance = list(
          abs_tol = 1e-8,
          rel_tol = 1e-8,
          verbose = FALSE
        ),
        robust = list()
      )
    )
  )
}


frontier_integration_weights <- function(
    frontier,
    model,
    point
) {
  rows <- frontier$weights$model == model &
    frontier$weights$point == point

  stats::setNames(
    frontier$weights$weight[rows],
    frontier$weights$asset[rows]
  )
}


test_that("frontier integration fixture has the analytical moments", {
  fixture <- make_frontier_integration_fixture()

  expect_equal(
    fixture$fit$sample$mean,
    fixture$sample_mean,
    tolerance = 1e-12
  )

  expect_equal(
    fixture$fit$sample$covariance,
    fixture$sample_covariance,
    tolerance = 1e-12
  )

  expect_equal(
    fixture$fit$posterior$mean,
    fixture$sample_mean,
    tolerance = 1e-12
  )

  expect_equal(
    fixture$fit$posterior$covariance,
    fixture$sample_covariance,
    tolerance = 1e-12
  )
})


test_that("rba_frontier solves all three models with real ROI solvers", {
  skip_if_frontier_integration_unavailable()

  fixture <- make_frontier_integration_fixture()

  frontier <- solve_frontier_integration_fixture(
    fixture = fixture,
    n_points = 5L
  )

  expect_s3_class(
    frontier,
    "rba_frontier"
  )

  expect_identical(
    unique(frontier$points$model),
    c(
      "sample",
      "bayesian",
      "robust"
    )
  )

  expect_equal(
    nrow(frontier$points),
    15L
  )

  expect_equal(
    nrow(frontier$weights),
    30L
  )

  expect_true(
    all(frontier$points$status == "optimal")
  )

  expect_true(
    all(is.finite(frontier$points$decision_return))
  )

  expect_true(
    all(is.finite(frontier$points$decision_variance))
  )

  expect_true(
    all(is.finite(frontier$points$decision_volatility))
  )

  expect_true(
    all(is.finite(frontier$weights$weight))
  )

  portfolio_id <- interaction(
    frontier$weights$model,
    frontier$weights$point,
    drop = TRUE
  )

  weight_sums <- tapply(
    frontier$weights$weight,
    portfolio_id,
    sum
  )

  expect_equal(
    as.numeric(weight_sums),
    rep(
      1,
      length(weight_sums)
    ),
    tolerance = 1e-6
  )

  expect_true(
    all(frontier$weights$weight >= -1e-6)
  )

  expect_true(
    all(frontier$weights$weight <= 1 + 1e-6)
  )
})


test_that("sample and Bayesian frontiers match the analytical geometry", {
  skip_if_frontier_integration_unavailable()

  fixture <- make_frontier_integration_fixture()

  frontier <- solve_frontier_integration_fixture(
    fixture = fixture,
    n_points = 5L
  )

  sample_points <- frontier$points[
    frontier$points$model == "sample",
  ]

  bayesian_points <- frontier$points[
    frontier$points$model == "bayesian",
  ]

  sample_weights <- frontier$weights[
    frontier$weights$model == "sample",
  ]

  bayesian_weights <- frontier$weights[
    frontier$weights$model == "bayesian",
  ]

  expected_minimum_weights <- c(
    asset_a = 9 / 13,
    asset_b = 4 / 13
  )

  expected_maximum_weights <- c(
    asset_a = 0,
    asset_b = 1
  )

  expect_equal(
    sample_points$target,
    bayesian_points$target,
    tolerance = 1e-6
  )

  expect_equal(
    sample_points$decision_return,
    bayesian_points$decision_return,
    tolerance = 1e-6
  )

  expect_identical(
    sample_weights$point,
    bayesian_weights$point
  )

  expect_identical(
    sample_weights$asset,
    bayesian_weights$asset
  )

  expect_equal(
    sample_weights$weight,
    bayesian_weights$weight,
    tolerance = 1e-5
  )

  expect_equal(
    frontier_integration_weights(
      frontier,
      model = "sample",
      point = 1L
    ),
    expected_minimum_weights,
    tolerance = 1e-5
  )

  expect_equal(
    frontier_integration_weights(
      frontier,
      model = "bayesian",
      point = 1L
    ),
    expected_minimum_weights,
    tolerance = 1e-5
  )

  expect_equal(
    frontier_integration_weights(
      frontier,
      model = "sample",
      point = 5L
    ),
    expected_maximum_weights,
    tolerance = 1e-5
  )

  expect_equal(
    frontier_integration_weights(
      frontier,
      model = "bayesian",
      point = 5L
    ),
    expected_maximum_weights,
    tolerance = 1e-5
  )
})


test_that("Bayesian frontier uses posterior modal covariance end-to-end", {
  skip_if_frontier_integration_unavailable()

  fixture <- make_frontier_integration_fixture()

  frontier <- solve_frontier_integration_fixture(
    fixture = fixture,
    n_points = 5L
  )

  sample_points <- frontier$points[
    frontier$points$model == "sample",
  ]

  bayesian_points <- frontier$points[
    frontier$points$model == "bayesian",
  ]

  covariance_strength <- fixture$fit$posterior$covariance_strength
  n_assets <- length(fixture$assets)

  expected_scale <- covariance_strength /
    (
      covariance_strength +
        n_assets +
        1
    )

  expect_equal(
    bayesian_points$decision_variance,
    expected_scale * sample_points$decision_variance,
    tolerance = 1e-5
  )

  expect_equal(
    bayesian_points$decision_volatility,
    sqrt(expected_scale) *
      sample_points$decision_volatility,
    tolerance = 1e-5
  )

  expect_true(
    all(is.na(sample_points$nominal_return))
  )

  expect_true(
    all(is.na(bayesian_points$nominal_return))
  )
})


test_that("robust frontier is economically re-evaluated after ECOS", {
  skip_if_frontier_integration_unavailable()

  fixture <- make_frontier_integration_fixture()

  frontier <- solve_frontier_integration_fixture(
    fixture = fixture,
    n_points = 5L
  )

  robust_points <- frontier$points[
    frontier$points$model == "robust",
  ]

  evaluations <- lapply(
    robust_points$point,
    function(point) {
      weights <- frontier_integration_weights(
        frontier = frontier,
        model = "robust",
        point = point
      )

      rba_worst_case(
        robustness = fixture$robustness,
        weights = weights
      )
    }
  )

  expected_decision_return <- vapply(
    evaluations,
    function(evaluation) {
      evaluation$mean$worst_case_value
    },
    numeric(1)
  )

  expected_decision_variance <- vapply(
    evaluations,
    function(evaluation) {
      evaluation$covariance$worst_case_value
    },
    numeric(1)
  )

  expected_nominal_return <- vapply(
    evaluations,
    function(evaluation) {
      evaluation$mean$center_value
    },
    numeric(1)
  )

  expected_nominal_variance <- vapply(
    evaluations,
    function(evaluation) {
      evaluation$covariance$center_value
    },
    numeric(1)
  )

  expect_equal(
    robust_points$decision_return,
    expected_decision_return,
    tolerance = 1e-6
  )

  expect_equal(
    robust_points$decision_variance,
    expected_decision_variance,
    tolerance = 1e-6
  )

  expect_equal(
    robust_points$nominal_return,
    expected_nominal_return,
    tolerance = 1e-6
  )

  expect_equal(
    robust_points$nominal_variance,
    expected_nominal_variance,
    tolerance = 1e-6
  )

  expect_true(
    all(
      robust_points$decision_return <=
        robust_points$nominal_return
    )
  )

  expect_true(
    all(
      robust_points$decision_variance >=
        robust_points$nominal_variance
    )
  )
})


test_that("rba_frontier respects turnover end-to-end", {
  skip_if_frontier_integration_unavailable()

  fixture <- make_frontier_integration_fixture(
    turnover = TRUE
  )

  frontier <- solve_frontier_integration_fixture(
    fixture = fixture,
    n_points = 4L
  )

  expect_true(
    all(frontier$points$status == "optimal")
  )

  portfolio_id <- interaction(
    frontier$weights$model,
    frontier$weights$point,
    drop = TRUE
  )

  row_groups <- split(
    seq_len(nrow(frontier$weights)),
    portfolio_id
  )

  turnover <- vapply(
    row_groups,
    function(rows) {
      weights <- stats::setNames(
        frontier$weights$weight[rows],
        frontier$weights$asset[rows]
      )

      0.5 * sum(
        abs(
          weights -
            fixture$reference_weights[names(weights)]
        )
      )
    },
    numeric(1)
  )

  weight_sums <- vapply(
    row_groups,
    function(rows) {
      sum(
        frontier$weights$weight[rows]
      )
    },
    numeric(1)
  )

  expect_true(
    all(turnover <= 0.10 + 1e-6)
  )

  expect_equal(
    unname(weight_sums),
    rep(
      1,
      length(weight_sums)
    ),
    tolerance = 1e-6
  )

  expect_true(
    all(frontier$weights$weight >= -1e-6)
  )
})
