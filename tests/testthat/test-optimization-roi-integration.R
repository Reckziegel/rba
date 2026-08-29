suppress_known_osqp_deprecation <- function(expr) {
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

skip_if_rba_roi_solver_unavailable <- function(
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


test_that("OSQP solves analytical minimum-variance portfolio", {
  skip_if_rba_roi_solver_unavailable(
    package = "ROI.plugin.osqp",
    solver = "osqp"
  )

  asset_names <- c(
    "asset_a",
    "asset_b"
  )

  constraints <- rba_constraints(
    assets = asset_names,
    fully_invested = TRUE
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  expected_returns <- c(
    asset_a = 0.05,
    asset_b = 0.08
  )

  covariance <- diag(
    c(
      0.04,
      0.09
    )
  )

  dimnames(covariance) <- list(
    asset_names,
    asset_names
  )

  problem <- rba_build_roi_mean_variance_problem(
    compiled = compiled,
    expected_returns = expected_returns,
    covariance = covariance,
    target = NULL
  )

  result <- suppress_known_osqp_deprecation(
    rba_solve_roi_problem(
      problem = problem,
      solver = "osqp",
      control = list(
        abs_tol = 1e-8,
        rel_tol = 1e-8,
        verbose = FALSE
      )
    )
  )

  weights <- rba_extract_roi_weights(
    result = result,
    problem = problem
  )

  expected_weights <- c(
    asset_a = 0.09 / 0.13,
    asset_b = 0.04 / 0.13
  )

  expected_variance <- drop(
    crossprod(
      expected_weights,
      covariance %*% expected_weights
    )
  )

  expect_identical(
    result$status,
    "optimal"
  )

  expect_equal(
    weights,
    expected_weights,
    tolerance = 1e-6
  )

  expect_equal(
    result$objective_value,
    expected_variance,
    tolerance = 1e-6
  )
})


test_that("OSQP handles singular augmented Hessian with turnover", {
  skip_if_rba_roi_solver_unavailable(
    package = "ROI.plugin.osqp",
    solver = "osqp"
  )

  asset_names <- c(
    "asset_a",
    "asset_b"
  )

  reference_weights <- c(
    asset_a = 0.80,
    asset_b = 0.20
  )

  constraints <- rba_constraints(
    assets = asset_names,
    fully_invested = TRUE,
    reference_weights = reference_weights,
    turnover_limit = 0
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  expected_returns <- c(
    asset_a = 0.05,
    asset_b = 0.08
  )

  covariance <- diag(
    c(
      0.04,
      0.09
    )
  )

  dimnames(covariance) <- list(
    asset_names,
    asset_names
  )

  problem <- rba_build_roi_mean_variance_problem(
    compiled = compiled,
    expected_returns = expected_returns,
    covariance = covariance,
    target = NULL
  )

  result <- suppress_known_osqp_deprecation(
    rba_solve_roi_problem(
      problem = problem,
      solver = "osqp",
      control = list(
        abs_tol = 1e-8,
        rel_tol = 1e-8,
        verbose = FALSE
      )
    )
  )

  weights <- rba_extract_roi_weights(
    result = result,
    problem = problem
  )

  expect_identical(
    result$status,
    "optimal"
  )

  expect_equal(
    weights,
    reference_weights,
    tolerance = 1e-6
  )

  expect_length(
    result$solution,
    4L
  )

  expect_equal(
    result$solution[3:4],
    c(
      0,
      0
    ),
    tolerance = 1e-6
  )
})


test_that("ECOS solves analytical robust minimum-risk portfolio", {
  skip_if_rba_roi_solver_unavailable(
    package = "ROI.plugin.ecos",
    solver = "ecos"
  )

  asset_names <- c(
    "asset_a",
    "asset_b"
  )

  constraints <- rba_constraints(
    assets = asset_names,
    fully_invested = TRUE
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  mean_center <- c(
    asset_a = 0.05,
    asset_b = 0.08
  )

  mean_dispersion <- diag(
    c(
      1,
      1
    )
  )

  dimnames(mean_dispersion) <- list(
    asset_names,
    asset_names
  )

  problem <- rba_build_roi_robust_problem(
    compiled = compiled,
    mean_center = mean_center,
    mean_dispersion = mean_dispersion,
    mean_radius = 1,
    target = NULL
  )

  result <- rba_solve_roi_problem(
    problem = problem,
    solver = "ecos"
  )

  weights <- rba_extract_roi_weights(
    result = result,
    problem = problem
  )

  expected_weights <- c(
    asset_a = 0.50,
    asset_b = 0.50
  )

  expected_risk_auxiliary <- sqrt(
    0.50
  )

  expect_identical(
    result$status,
    "optimal"
  )

  expect_equal(
    weights,
    expected_weights,
    tolerance = 1e-6
  )

  expect_equal(
    result$objective_value,
    expected_risk_auxiliary,
    tolerance = 1e-6
  )
})


test_that("ECOS solves analytical maximum-return portfolio", {
  skip_if_rba_roi_solver_unavailable(
    package = "ROI.plugin.ecos",
    solver = "ecos"
  )

  asset_names <- c(
    "asset_a",
    "asset_b"
  )

  constraints <- rba_constraints(
    assets = asset_names,
    fully_invested = TRUE,
    long_only = TRUE
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  expected_returns <- c(
    asset_a = 0.05,
    asset_b = 0.08
  )

  problem <- rba_build_roi_maximum_return_problem(
    compiled = compiled,
    expected_returns = expected_returns
  )

  result <- rba_solve_roi_problem(
    problem = problem,
    solver = "ecos"
  )

  weights <- rba_extract_roi_weights(
    result = result,
    problem = problem
  )

  expect_identical(
    result$status,
    "optimal"
  )

  expect_equal(
    weights,
    c(
      asset_a = 0,
      asset_b = 1
    ),
    tolerance = 1e-6
  )

  expect_equal(
    result$objective_value,
    0.08,
    tolerance = 1e-6
  )
})


test_that("ECOS robust maximum return matches analytical solution", {
  skip_if_rba_roi_solver_unavailable(
    package = "ROI.plugin.ecos",
    solver = "ecos"
  )

  asset_names <- c(
    "asset_a",
    "asset_b"
  )

  constraints <- rba_constraints(
    assets = asset_names,
    fully_invested = TRUE
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  mean_center <- c(
    asset_a = 0.10,
    asset_b = 0.10
  )

  mean_dispersion <- diag(
    c(
      0.01,
      0.01
    )
  )

  dimnames(mean_dispersion) <- list(
    asset_names,
    asset_names
  )

  mean_radius <- 0.20

  problem <- rba_build_roi_robust_maximum_return_problem(
    compiled = compiled,
    mean_center = mean_center,
    mean_dispersion = mean_dispersion,
    mean_radius = mean_radius
  )

  result <- rba_solve_roi_problem(
    problem = problem,
    solver = "ecos"
  )

  weights <- rba_extract_roi_weights(
    result = result,
    problem = problem
  )

  expected_weights <- c(
    asset_a = 0.50,
    asset_b = 0.50
  )

  expected_dispersion <- sqrt(
    drop(
      crossprod(
        expected_weights,
        mean_dispersion %*% expected_weights
      )
    )
  )

  expected_return <- 0.10 -
    mean_radius * expected_dispersion

  expect_identical(
    result$status,
    "optimal"
  )

  expect_equal(
    weights,
    expected_weights,
    tolerance = 1e-6
  )

  expect_equal(
    result$objective_value,
    expected_return,
    tolerance = 1e-6
  )
})


test_that("ECOS solves robust frontier point with target constraint", {
  skip_if_rba_roi_solver_unavailable(
    package = "ROI.plugin.ecos",
    solver = "ecos"
  )

  asset_names <- c(
    "asset_a",
    "asset_b"
  )

  constraints <- rba_constraints(
    assets = asset_names,
    fully_invested = TRUE
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  mean_center <- c(
    asset_a = 0.10,
    asset_b = 0.10
  )

  mean_dispersion <- diag(
    c(
      0.01,
      0.01
    )
  )

  dimnames(mean_dispersion) <- list(
    asset_names,
    asset_names
  )

  problem <- rba_build_roi_robust_problem(
    compiled = compiled,
    mean_center = mean_center,
    mean_dispersion = mean_dispersion,
    mean_radius = 0.20,
    target = 0.08
  )

  result <- rba_solve_roi_problem(
    problem = problem,
    solver = "ecos"
  )

  weights <- rba_extract_roi_weights(
    result = result,
    problem = problem
  )

  expected_weights <- c(
    asset_a = 0.50,
    asset_b = 0.50
  )

  robust_return <- drop(
    crossprod(
      weights,
      mean_center
    )
  ) -
    0.20 * sqrt(
      drop(
        crossprod(
          weights,
          mean_dispersion %*% weights
        )
      )
    )

  expect_identical(
    result$status,
    "optimal"
  )

  expect_equal(
    weights,
    expected_weights,
    tolerance = 1e-6
  )

  expect_gte(
    robust_return,
    0.08 - 1e-6
  )
})

test_that("OSQP solves zero-Hessian maximum-return QP", {
  skip_if_rba_roi_solver_unavailable(
    package = "ROI.plugin.osqp",
    solver = "osqp"
  )

  asset_names <- c(
    "asset_a",
    "asset_b"
  )

  constraints <- rba_constraints(
    assets = asset_names,
    fully_invested = TRUE,
    long_only = TRUE
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  expected_returns <- c(
    asset_a = 0.05,
    asset_b = 0.08
  )

  problem <- rba_build_roi_quadratic_maximum_return_problem(
    compiled = compiled,
    expected_returns = expected_returns
  )

  result <- suppress_known_osqp_deprecation(
    rba_solve_roi_problem(
      problem = problem,
      solver = "osqp",
      control = list(
        abs_tol = 1e-8,
        rel_tol = 1e-8,
        verbose = FALSE
      )
    )
  )

  weights <- rba_extract_roi_weights(
    result = result,
    problem = problem
  )

  expect_identical(
    result$status,
    "optimal"
  )

  expect_equal(
    weights,
    c(
      asset_a = 0,
      asset_b = 1
    ),
    tolerance = 1e-6
  )

  expect_equal(
    result$objective_value,
    0.08,
    tolerance = 1e-6
  )
})
