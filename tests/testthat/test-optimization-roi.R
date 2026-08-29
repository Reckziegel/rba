test_that("ROI base requires compiled constraints", {
  constraints <- rba_constraints(
    assets = 2L
  )

  expect_error(
    rba_build_roi_base(constraints),
    "rba_compiled_constraints"
  )
})


test_that("ROI base does not introduce implicit long-only bounds", {
  constraints <- rba_constraints(
    assets = 2L,
    fully_invested = FALSE
  )

  compiled <- rba_compile_constraints(constraints)
  roi_base <- rba_build_roi_base(compiled)

  bounds <- as.data.frame(roi_base$bounds)

  expect_equal(
    bounds$lower,
    c(-Inf, -Inf)
  )

  expect_equal(
    bounds$upper,
    c(Inf, Inf)
  )

  expect_null(
    roi_base$constraints
  )
})


test_that("ROI bounds reproduce compiled bounds exactly", {
  constraints <- rba_constraints(
    assets = c(
      "asset_b",
      "asset_a"
    ),
    fully_invested = FALSE,
    lower_bounds = c(
      -0.25,
      0.10
    ),
    upper_bounds = c(
      0.80,
      0.70
    )
  )

  compiled <- rba_compile_constraints(constraints)
  roi_base <- rba_build_roi_base(compiled)

  bounds <- as.data.frame(roi_base$bounds)

  expect_equal(
    bounds$lower,
    unname(compiled$lower)
  )

  expect_equal(
    bounds$upper,
    unname(compiled$upper)
  )
})


test_that("ROI bounds preserve effective long-only bounds", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    ),
    fully_invested = FALSE,
    long_only = TRUE,
    upper_bounds = c(
      0.80,
      0.90
    )
  )

  compiled <- rba_compile_constraints(constraints)
  roi_base <- rba_build_roi_base(compiled)

  bounds <- as.data.frame(roi_base$bounds)

  expect_equal(
    bounds$lower,
    c(0, 0)
  )

  expect_equal(
    bounds$upper,
    c(0.80, 0.90)
  )
})


test_that("ROI equality constraints reproduce the compiled budget", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b",
      "asset_c"
    ),
    fully_invested = TRUE
  )

  compiled <- rba_compile_constraints(constraints)
  roi_base <- rba_build_roi_base(compiled)

  expected <- ROI::L_constraint(
    L = compiled$a_eq,
    dir = rep(
      "==",
      nrow(compiled$a_eq)
    ),
    rhs = compiled$b_eq,
    names = names(compiled$lower)
  )

  expect_s3_class(
    roi_base$constraints,
    "L_constraint"
  )

  expect_true(
    ROI::equal(
      roi_base$constraints,
      expected
    )
  )
})


test_that("ROI turnover constraints preserve exact algebraic form", {
  reference_weights <- c(
    asset_a = 0.60,
    asset_b = 0.40
  )

  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    ),
    fully_invested = TRUE,
    reference_weights = reference_weights,
    turnover_limit = 0.20
  )

  compiled <- rba_compile_constraints(constraints)
  roi_base <- rba_build_roi_base(compiled)

  expected_equalities <- ROI::L_constraint(
    L = compiled$a_eq,
    dir = rep(
      "==",
      nrow(compiled$a_eq)
    ),
    rhs = compiled$b_eq,
    names = names(compiled$lower)
  )

  expected_inequalities <- ROI::L_constraint(
    L = compiled$a_ineq,
    dir = rep(
      "<=",
      nrow(compiled$a_ineq)
    ),
    rhs = compiled$b_ineq,
    names = names(compiled$lower)
  )

  expected <- rbind(
    expected_equalities,
    expected_inequalities,
    use.names = FALSE
  )

  expect_true(
    ROI::equal(
      roi_base$constraints,
      expected
    )
  )
})


test_that("ROI turnover auxiliaries retain non-negative bounds", {
  reference_weights <- c(
    asset_a = 0.50,
    asset_b = 0.50
  )

  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    ),
    fully_invested = FALSE,
    reference_weights = reference_weights,
    turnover_limit = 0.15
  )

  compiled <- rba_compile_constraints(constraints)
  roi_base <- rba_build_roi_base(compiled)

  bounds <- as.data.frame(roi_base$bounds)

  expect_equal(
    bounds$lower,
    c(
      -Inf,
      -Inf,
      0,
      0
    )
  )

  expect_equal(
    bounds$upper,
    rep(
      Inf,
      4
    )
  )
})


test_that("ROI base preserves compiled variable metadata exactly", {
  reference_weights <- c(
    asset_b = 0.55,
    asset_a = 0.45
  )

  constraints <- rba_constraints(
    assets = c(
      "asset_b",
      "asset_a"
    ),
    reference_weights = reference_weights,
    turnover_limit = 0.10
  )

  compiled <- rba_compile_constraints(constraints)
  roi_base <- rba_build_roi_base(compiled)

  expect_identical(
    roi_base$variables,
    compiled$variables
  )

  expect_identical(
    roi_base$metadata,
    compiled$metadata
  )

  expect_identical(
    roi_base$variables$asset,
    c(
      "asset_b",
      "asset_a",
      "asset_b",
      "asset_a"
    )
  )

  expect_identical(
    roi_base$variables$role,
    c(
      "weight",
      "weight",
      "turnover_auxiliary",
      "turnover_auxiliary"
    )
  )
})


test_that("ROI base preserves unnamed asset universes", {
  constraints <- rba_constraints(
    assets = 2L,
    fully_invested = TRUE
  )

  compiled <- rba_compile_constraints(constraints)
  roi_base <- rba_build_roi_base(compiled)

  expect_null(
    rba_roi_variable_names(compiled)
  )

  expect_true(
    all(is.na(roi_base$variables$asset))
  )
})


test_that("ROI bridge never silently reconciles inconsistent names", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    ),
    fully_invested = TRUE
  )

  compiled <- rba_compile_constraints(constraints)

  colnames(compiled$a_eq) <- rev(
    colnames(compiled$a_eq)
  )

  expect_error(
    rba_build_roi_base(compiled),
    "compiled variable names are inconsistent"
  )
})


test_that("building the ROI base does not mutate compiled constraints", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    ),
    fully_invested = TRUE,
    long_only = TRUE
  )

  compiled <- rba_compile_constraints(constraints)
  original <- compiled

  invisible(
    rba_build_roi_base(compiled)
  )

  expect_identical(
    compiled,
    original
  )
})

test_that("mean-variance builder creates a quadratic ROI problem", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    ),
    fully_invested = TRUE
  )

  compiled <- rba_compile_constraints(constraints)

  expected_returns <- c(
    asset_a = 0.08,
    asset_b = 0.12
  )

  covariance <- matrix(
    c(
      0.04, 0.01,
      0.01, 0.09
    ),
    nrow = 2L,
    byrow = TRUE,
    dimnames = list(
      names(expected_returns),
      names(expected_returns)
    )
  )

  problem <- rba_build_roi_mean_variance_problem(
    compiled = compiled,
    expected_returns = expected_returns,
    covariance = covariance,
    target = 0.10
  )

  expect_s3_class(
    problem$op,
    "OP"
  )

  expect_s3_class(
    ROI::objective(problem$op),
    "Q_objective"
  )

  expect_false(
    ROI::maximum(problem$op)
  )

  expect_identical(
    problem$metadata$task,
    "frontier_point"
  )

  expect_identical(
    problem$metadata$problem_type,
    "quadratic_program"
  )

  expect_identical(
    problem$metadata$target,
    0.10
  )
})


test_that("variance objective uses twice the covariance matrix", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    ),
    fully_invested = FALSE
  )

  compiled <- rba_compile_constraints(constraints)

  expected_returns <- c(
    asset_a = 0.05,
    asset_b = 0.10
  )

  covariance <- matrix(
    c(
      0.04, 0.01,
      0.01, 0.09
    ),
    nrow = 2L,
    byrow = TRUE,
    dimnames = list(
      names(expected_returns),
      names(expected_returns)
    )
  )

  problem <- rba_build_roi_mean_variance_problem(
    compiled = compiled,
    expected_returns = expected_returns,
    covariance = covariance,
    target = 0.07
  )

  expected_objective <- ROI::Q_objective(
    Q = 2 * unname(covariance),
    L = c(0, 0),
    names = names(compiled$lower)
  )

  actual_objective <- ROI::as.Q_objective(
    ROI::objective(problem$op)
  )

  actual_terms <- terms(actual_objective)
  expected_terms <- terms(expected_objective)

  expect_true(
    ROI::equal(
      actual_terms$Q,
      expected_terms$Q
    )
  )

  expect_true(
    ROI::equal(
      actual_terms$L,
      expected_terms$L
    )
  )

  expect_identical(
    actual_terms$names,
    expected_terms$names
  )
})


test_that("turnover auxiliaries receive no quadratic penalty", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    ),
    fully_invested = TRUE,
    reference_weights = c(
      asset_a = 0.60,
      asset_b = 0.40
    ),
    turnover_limit = 0.20
  )

  compiled <- rba_compile_constraints(constraints)

  expected_returns <- c(
    asset_a = 0.06,
    asset_b = 0.11
  )

  covariance <- matrix(
    c(
      0.04, 0.01,
      0.01, 0.09
    ),
    nrow = 2L,
    byrow = TRUE,
    dimnames = list(
      names(expected_returns),
      names(expected_returns)
    )
  )

  problem <- rba_build_roi_mean_variance_problem(
    compiled = compiled,
    expected_returns = expected_returns,
    covariance = covariance,
    target = 0.08
  )

  expected_quadratic <- matrix(
    0,
    nrow = 4L,
    ncol = 4L
  )

  expected_quadratic[1:2, 1:2] <- 2 * unname(
    covariance
  )

  expected_objective <- ROI::Q_objective(
    Q = expected_quadratic,
    L = numeric(4L),
    names = names(compiled$lower)
  )

  actual_objective <- ROI::as.Q_objective(
    ROI::objective(problem$op)
  )

  actual_terms <- terms(actual_objective)
  expected_terms <- terms(expected_objective)

  expect_true(
    ROI::equal(
      actual_terms$Q,
      expected_terms$Q
    )
  )

  expect_true(
    ROI::equal(
      actual_terms$L,
      expected_terms$L
    )
  )

  expect_identical(
    actual_terms$names,
    expected_terms$names
  )
})


test_that("return target acts only on weight variables", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    ),
    fully_invested = FALSE,
    reference_weights = c(
      asset_a = 0.50,
      asset_b = 0.50
    ),
    turnover_limit = 0.20
  )

  compiled <- rba_compile_constraints(constraints)

  expected_returns <- c(
    asset_a = 0.06,
    asset_b = 0.10
  )

  covariance <- matrix(
    c(
      0.05, 0.01,
      0.01, 0.08
    ),
    nrow = 2L,
    byrow = TRUE,
    dimnames = list(
      names(expected_returns),
      names(expected_returns)
    )
  )

  problem <- rba_build_roi_mean_variance_problem(
    compiled = compiled,
    expected_returns = expected_returns,
    covariance = covariance,
    target = 0.08
  )

  expected_base <- rba_build_roi_base(compiled)

  expected_target <- ROI::L_constraint(
    L = matrix(
      c(
        0.06,
        0.10,
        0,
        0
      ),
      nrow = 1L
    ),
    dir = ">=",
    rhs = 0.08,
    names = names(compiled$lower)
  )

  expected_constraints <- rbind(
    expected_base$constraints,
    expected_target,
    use.names = FALSE
  )

  expect_true(
    ROI::equal(
      ROI::constraints(problem$op),
      expected_constraints
    )
  )
})


test_that("target is appended after portfolio constraints", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    ),
    fully_invested = TRUE
  )

  compiled <- rba_compile_constraints(constraints)

  expected_returns <- c(
    asset_a = 0.04,
    asset_b = 0.09
  )

  covariance <- matrix(
    c(
      0.03, 0.01,
      0.01, 0.07
    ),
    nrow = 2L,
    byrow = TRUE,
    dimnames = list(
      names(expected_returns),
      names(expected_returns)
    )
  )

  problem <- rba_build_roi_mean_variance_problem(
    compiled = compiled,
    expected_returns = expected_returns,
    covariance = covariance,
    target = 0.06
  )

  expected_base <- rba_build_roi_base(compiled)

  expected_target <- ROI::L_constraint(
    L = matrix(
      c(
        0.04,
        0.09
      ),
      nrow = 1L
    ),
    dir = ">=",
    rhs = 0.06,
    names = names(compiled$lower)
  )

  expected_constraints <- rbind(
    expected_base$constraints,
    expected_target,
    use.names = FALSE
  )

  expect_true(
    ROI::equal(
      ROI::constraints(problem$op),
      expected_constraints
    )
  )
})


test_that("NULL target creates a minimum-risk problem", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    ),
    fully_invested = TRUE
  )

  compiled <- rba_compile_constraints(constraints)

  expected_returns <- c(
    asset_a = 0.05,
    asset_b = 0.10
  )

  covariance <- matrix(
    c(
      0.04, 0.01,
      0.01, 0.09
    ),
    nrow = 2L,
    byrow = TRUE,
    dimnames = list(
      names(expected_returns),
      names(expected_returns)
    )
  )

  problem <- rba_build_roi_mean_variance_problem(
    compiled = compiled,
    expected_returns = expected_returns,
    covariance = covariance,
    target = NULL
  )

  roi_base <- rba_build_roi_base(compiled)

  expect_true(
    ROI::equal(
      ROI::constraints(problem$op),
      roi_base$constraints
    )
  )

  expect_identical(
    problem$metadata$task,
    "minimum_risk"
  )

  expect_null(
    problem$metadata$target
  )
})


test_that("unconstrained minimum risk remains unconstrained in ROI", {
  constraints <- rba_constraints(
    assets = 2L,
    fully_invested = FALSE
  )

  compiled <- rba_compile_constraints(constraints)

  expected_returns <- c(
    0.05,
    0.08
  )

  covariance <- matrix(
    c(
      0.04, 0.01,
      0.01, 0.06
    ),
    nrow = 2L,
    byrow = TRUE
  )

  problem <- rba_build_roi_mean_variance_problem(
    compiled = compiled,
    expected_returns = expected_returns,
    covariance = covariance,
    target = NULL
  )

  expect_s3_class(
    ROI::constraints(problem$op),
    "NO_constraint"
  )

  bounds <- as.data.frame(
    ROI::bounds(problem$op)
  )

  expect_equal(
    bounds$lower,
    c(
      -Inf,
      -Inf
    )
  )

  expect_equal(
    bounds$upper,
    c(
      Inf,
      Inf
    )
  )
})


test_that("mean-variance problem preserves compiled bounds", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    ),
    fully_invested = TRUE,
    lower_bounds = c(
      -0.20,
      0.10
    ),
    upper_bounds = c(
      0.80,
      0.90
    )
  )

  compiled <- rba_compile_constraints(constraints)

  expected_returns <- c(
    asset_a = 0.05,
    asset_b = 0.09
  )

  covariance <- matrix(
    c(
      0.04, 0.01,
      0.01, 0.07
    ),
    nrow = 2L,
    byrow = TRUE,
    dimnames = list(
      names(expected_returns),
      names(expected_returns)
    )
  )

  problem <- rba_build_roi_mean_variance_problem(
    compiled = compiled,
    expected_returns = expected_returns,
    covariance = covariance,
    target = 0.07
  )

  roi_base <- rba_build_roi_base(compiled)

  expect_true(
    ROI::equal(
      ROI::bounds(problem$op),
      roi_base$bounds
    )
  )
})


test_that("mean-variance statistics preserve exact asset order", {
  constraints <- rba_constraints(
    assets = c(
      "asset_b",
      "asset_a"
    ),
    fully_invested = TRUE
  )

  compiled <- rba_compile_constraints(constraints)

  covariance <- matrix(
    c(
      0.05, 0.01,
      0.01, 0.04
    ),
    nrow = 2L,
    byrow = TRUE,
    dimnames = list(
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

  expect_no_error(
    rba_build_roi_mean_variance_problem(
      compiled = compiled,
      expected_returns = c(
        asset_b = 0.10,
        asset_a = 0.06
      ),
      covariance = covariance,
      target = 0.08
    )
  )

  expect_error(
    rba_build_roi_mean_variance_problem(
      compiled = compiled,
      expected_returns = c(
        asset_a = 0.06,
        asset_b = 0.10
      ),
      covariance = covariance,
      target = 0.08
    ),
    "exactly match"
  )
})


test_that("covariance names cannot silently reorder assets", {
  constraints <- rba_constraints(
    assets = c(
      "asset_b",
      "asset_a"
    )
  )

  compiled <- rba_compile_constraints(constraints)

  covariance <- matrix(
    c(
      0.04, 0.01,
      0.01, 0.05
    ),
    nrow = 2L,
    byrow = TRUE,
    dimnames = list(
      c(
        "asset_a",
        "asset_b"
      ),
      c(
        "asset_a",
        "asset_b"
      )
    )
  )

  expect_error(
    rba_build_roi_mean_variance_problem(
      compiled = compiled,
      expected_returns = c(
        asset_b = 0.10,
        asset_a = 0.06
      ),
      covariance = covariance,
      target = 0.08
    ),
    "exactly match"
  )
})


test_that("unnamed universes reject named optimization statistics", {
  constraints <- rba_constraints(
    assets = 2L,
    fully_invested = TRUE
  )

  compiled <- rba_compile_constraints(constraints)

  covariance <- matrix(
    c(
      0.04, 0.01,
      0.01, 0.06
    ),
    nrow = 2L,
    byrow = TRUE
  )

  expect_error(
    rba_build_roi_mean_variance_problem(
      compiled = compiled,
      expected_returns = c(
        asset_a = 0.05,
        asset_b = 0.08
      ),
      covariance = covariance,
      target = 0.06
    ),
    "asset universe is unnamed"
  )
})


test_that("mean-variance builder validates covariance symmetry", {
  constraints <- rba_constraints(
    assets = 2L
  )

  compiled <- rba_compile_constraints(constraints)

  covariance <- matrix(
    c(
      0.04, 0.02,
      0.01, 0.06
    ),
    nrow = 2L,
    byrow = TRUE
  )

  expect_error(
    rba_build_roi_mean_variance_problem(
      compiled = compiled,
      expected_returns = c(
        0.05,
        0.08
      ),
      covariance = covariance,
      target = 0.06
    ),
    "must be symmetric"
  )
})


test_that("mean-variance builder validates target", {
  constraints <- rba_constraints(
    assets = 2L
  )

  compiled <- rba_compile_constraints(constraints)

  covariance <- diag(
    c(
      0.04,
      0.06
    )
  )

  expect_error(
    rba_build_roi_mean_variance_problem(
      compiled = compiled,
      expected_returns = c(
        0.05,
        0.08
      ),
      covariance = covariance,
      target = Inf
    ),
    "single finite numeric"
  )

  expect_error(
    rba_build_roi_mean_variance_problem(
      compiled = compiled,
      expected_returns = c(
        0.05,
        0.08
      ),
      covariance = covariance,
      target = c(
        0.05,
        0.06
      )
    ),
    "single finite numeric"
  )
})


test_that("building mean-variance problem does not mutate inputs", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    ),
    fully_invested = TRUE
  )

  compiled <- rba_compile_constraints(constraints)

  expected_returns <- c(
    asset_a = 0.05,
    asset_b = 0.08
  )

  covariance <- matrix(
    c(
      0.04, 0.01,
      0.01, 0.06
    ),
    nrow = 2L,
    byrow = TRUE,
    dimnames = list(
      names(expected_returns),
      names(expected_returns)
    )
  )

  compiled_original <- compiled
  returns_original <- expected_returns
  covariance_original <- covariance

  invisible(
    rba_build_roi_mean_variance_problem(
      compiled = compiled,
      expected_returns = expected_returns,
      covariance = covariance,
      target = 0.06
    )
  )

  expect_identical(
    compiled,
    compiled_original
  )

  expect_identical(
    expected_returns,
    returns_original
  )

  expect_identical(
    covariance,
    covariance_original
  )
})

test_that("robust builder creates a second-order cone problem", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    ),
    fully_invested = TRUE
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  mean_center <- c(
    asset_a = 0.06,
    asset_b = 0.10
  )

  mean_dispersion <- matrix(
    c(
      0.04, 0.01,
      0.01, 0.09
    ),
    nrow = 2L,
    byrow = TRUE,
    dimnames = list(
      names(mean_center),
      names(mean_center)
    )
  )

  problem <- rba_build_roi_robust_problem(
    compiled = compiled,
    mean_center = mean_center,
    mean_dispersion = mean_dispersion,
    mean_radius = 1.5,
    target = 0.05
  )

  expect_s3_class(
    problem$op,
    "OP"
  )

  expect_s3_class(
    ROI::constraints(problem$op),
    "C_constraint"
  )

  expect_false(
    ROI::maximum(problem$op)
  )

  expect_identical(
    problem$metadata$task,
    "frontier_point"
  )

  expect_identical(
    problem$metadata$problem_type,
    "second_order_cone_program"
  )

  expect_identical(
    problem$metadata$target,
    0.05
  )
})


test_that("robust builder appends one risk auxiliary variable", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    )
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  mean_center <- c(
    asset_a = 0.05,
    asset_b = 0.09
  )

  mean_dispersion <- diag(
    c(
      0.04,
      0.09
    )
  )

  dimnames(mean_dispersion) <- list(
    names(mean_center),
    names(mean_center)
  )

  problem <- rba_build_roi_robust_problem(
    compiled = compiled,
    mean_center = mean_center,
    mean_dispersion = mean_dispersion,
    mean_radius = 1,
    target = 0.04
  )

  expect_equal(
    nrow(problem$variables),
    compiled$metadata$n_variables + 1L
  )

  expect_identical(
    tail(
      problem$variables$role,
      1L
    ),
    "risk_auxiliary"
  )

  expect_true(
    is.na(
      tail(
        problem$variables$asset,
        1L
      )
    )
  )

  expect_identical(
    tail(
      problem$variables$index,
      1L
    ),
    compiled$metadata$n_variables + 1L
  )

  expect_identical(
    problem$metadata$n_variables,
    compiled$metadata$n_variables + 1L
  )

  expect_true(
    problem$metadata$has_risk_auxiliary
  )
})


test_that("risk auxiliary is non-negative and otherwise unbounded", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    ),
    fully_invested = FALSE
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
      0.04,
      0.06
    )
  )

  dimnames(mean_dispersion) <- list(
    names(mean_center),
    names(mean_center)
  )

  problem <- rba_build_roi_robust_problem(
    compiled = compiled,
    mean_center = mean_center,
    mean_dispersion = mean_dispersion,
    mean_radius = 1,
    target = 0.04
  )

  bounds <- as.data.frame(
    ROI::bounds(problem$op)
  )

  expect_equal(
    bounds$lower,
    c(
      -Inf,
      -Inf,
      0
    )
  )

  expect_equal(
    bounds$upper,
    c(
      Inf,
      Inf,
      Inf
    )
  )
})


test_that("robust objective minimizes only the risk auxiliary", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    ),
    reference_weights = c(
      asset_a = 0.60,
      asset_b = 0.40
    ),
    turnover_limit = 0.20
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
      0.04,
      0.06
    )
  )

  dimnames(mean_dispersion) <- list(
    names(mean_center),
    names(mean_center)
  )

  problem <- rba_build_roi_robust_problem(
    compiled = compiled,
    mean_center = mean_center,
    mean_dispersion = mean_dispersion,
    mean_radius = 1,
    target = 0.04
  )

  actual_objective <- ROI::as.L_objective(
    ROI::objective(problem$op)
  )

  actual_terms <- terms(
    actual_objective
  )

  expect_equal(
    as.matrix(actual_terms$L),
    matrix(
      c(
        0,
        0,
        0,
        0,
        1
      ),
      nrow = 1L
    )
  )
})


test_that("robust return constraint has exact economic coefficients", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    ),
    fully_invested = FALSE,
    reference_weights = c(
      asset_a = 0.50,
      asset_b = 0.50
    ),
    turnover_limit = 0.20
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  mean_center <- c(
    asset_a = 0.06,
    asset_b = 0.10
  )

  constraint <- rba_build_roi_robust_return_constraint(
    compiled = compiled,
    mean_center = mean_center,
    mean_radius = 1.25,
    target = 0.04
  )

  constraint_terms <- terms(
    constraint
  )

  expect_equal(
    as.matrix(constraint_terms$L),
    matrix(
      c(
        0.06,
        0.10,
        0,
        0,
        -1.25
      ),
      nrow = 1L
    )
  )

  expect_identical(
    constraint_terms$dir,
    ">="
  )

  expect_equal(
    constraint_terms$rhs,
    0.04
  )
})


test_that("risk cone has the exact second-order cone representation", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    ),
    fully_invested = FALSE
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  mean_dispersion <- matrix(
    c(
      0.04, 0.01,
      0.01, 0.09
    ),
    nrow = 2L,
    byrow = TRUE
  )

  chol_dispersion <- chol(
    mean_dispersion
  )

  constraint <- rba_build_roi_risk_cone(
    compiled = compiled,
    chol_dispersion = chol_dispersion
  )

  constraint_terms <- terms(
    constraint
  )

  expected_matrix <- matrix(
    0,
    nrow = 3L,
    ncol = 3L
  )

  expected_matrix[1L, 3L] <- -1
  expected_matrix[2:3, 1:2] <- -chol_dispersion

  expect_equal(
    as.matrix(constraint_terms$L),
    expected_matrix
  )

  expect_equal(
    constraint_terms$rhs,
    numeric(3L)
  )

  expect_identical(
    constraint_terms$cones$cone,
    rep(
      3L,
      3L
    )
  )

  expect_length(
    unique(constraint_terms$cones$id),
    1L
  )
})


test_that("risk cone slack equals risk auxiliary followed by transformed weights", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    ),
    fully_invested = FALSE
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  mean_dispersion <- matrix(
    c(
      0.04, 0.01,
      0.01, 0.09
    ),
    nrow = 2L,
    byrow = TRUE
  )

  chol_dispersion <- chol(
    mean_dispersion
  )

  constraint <- rba_build_roi_risk_cone(
    compiled = compiled,
    chol_dispersion = chol_dispersion
  )

  weights <- c(
    0.40,
    -0.20
  )

  risk <- sqrt(
    drop(
      crossprod(
        weights,
        mean_dispersion %*% weights
      )
    )
  )

  x <- c(
    weights,
    risk
  )

  constraint_terms <- terms(
    constraint
  )

  slack <- constraint_terms$rhs -
    drop(
      as.matrix(
        constraint_terms$L
      ) %*% x
    )

  expect_equal(
    slack[1L],
    risk
  )

  expect_equal(
    slack[2:3],
    drop(
      chol_dispersion %*% weights
    )
  )

  expect_equal(
    sqrt(
      sum(
        slack[2:3]^2
      )
    ),
    slack[1L]
  )
})


test_that("risk cone ignores turnover auxiliary variables", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    ),
    fully_invested = TRUE,
    reference_weights = c(
      asset_a = 0.60,
      asset_b = 0.40
    ),
    turnover_limit = 0.20
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  mean_dispersion <- diag(
    c(
      0.04,
      0.09
    )
  )

  constraint <- rba_build_roi_risk_cone(
    compiled = compiled,
    chol_dispersion = chol(
      mean_dispersion
    )
  )

  constraint_matrix <- as.matrix(
    terms(constraint)$L
  )

  turnover_indices <- which(
    compiled$variables$role ==
      "turnover_auxiliary"
  )

  expect_equal(
    constraint_matrix[
      ,
      turnover_indices,
      drop = FALSE
    ],
    matrix(
      0,
      nrow = 3L,
      ncol = 2L
    )
  )
})


test_that("NULL target creates robust minimum-risk problem", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    ),
    fully_invested = TRUE
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  mean_center <- c(
    asset_a = 0.05,
    asset_b = 0.09
  )

  mean_dispersion <- diag(
    c(
      0.04,
      0.08
    )
  )

  dimnames(mean_dispersion) <- list(
    names(mean_center),
    names(mean_center)
  )

  problem <- rba_build_roi_robust_problem(
    compiled = compiled,
    mean_center = mean_center,
    mean_dispersion = mean_dispersion,
    mean_radius = 1.25,
    target = NULL
  )

  expect_identical(
    problem$metadata$task,
    "minimum_risk"
  )

  expect_null(
    problem$metadata$target
  )

  expect_s3_class(
    ROI::constraints(problem$op),
    "C_constraint"
  )
})


test_that("robust problem preserves exact asset identity", {
  constraints <- rba_constraints(
    assets = c(
      "asset_b",
      "asset_a"
    )
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  mean_dispersion <- matrix(
    c(
      0.05, 0.01,
      0.01, 0.04
    ),
    nrow = 2L,
    byrow = TRUE,
    dimnames = list(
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

  expect_no_error(
    rba_build_roi_robust_problem(
      compiled = compiled,
      mean_center = c(
        asset_b = 0.10,
        asset_a = 0.06
      ),
      mean_dispersion = mean_dispersion,
      mean_radius = 1,
      target = 0.05
    )
  )

  expect_error(
    rba_build_roi_robust_problem(
      compiled = compiled,
      mean_center = c(
        asset_a = 0.06,
        asset_b = 0.10
      ),
      mean_dispersion = mean_dispersion,
      mean_radius = 1,
      target = 0.05
    ),
    "exactly match"
  )
})


test_that("robust problem rejects non-positive-definite dispersion", {
  constraints <- rba_constraints(
    assets = 2L
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  mean_dispersion <- matrix(
    c(
      1, 1,
      1, 1
    ),
    nrow = 2L,
    byrow = TRUE
  )

  expect_error(
    rba_build_roi_robust_problem(
      compiled = compiled,
      mean_center = c(
        0.05,
        0.08
      ),
      mean_dispersion = mean_dispersion,
      mean_radius = 1,
      target = 0.04
    ),
    "positive definite"
  )
})


test_that("robust problem validates mean radius exactly", {
  constraints <- rba_constraints(
    assets = 2L
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  mean_dispersion <- diag(
    c(
      0.04,
      0.08
    )
  )

  expect_error(
    rba_build_roi_robust_problem(
      compiled = compiled,
      mean_center = c(
        0.05,
        0.08
      ),
      mean_dispersion = mean_dispersion,
      mean_radius = -0.01,
      target = 0.04
    ),
    "non-negative"
  )

  expect_no_error(
    rba_build_roi_robust_problem(
      compiled = compiled,
      mean_center = c(
        0.05,
        0.08
      ),
      mean_dispersion = mean_dispersion,
      mean_radius = 0,
      target = 0.04
    )
  )
})


test_that("building robust problem does not mutate inputs", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    )
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  mean_center <- c(
    asset_a = 0.05,
    asset_b = 0.08
  )

  mean_dispersion <- matrix(
    c(
      0.04, 0.01,
      0.01, 0.06
    ),
    nrow = 2L,
    byrow = TRUE,
    dimnames = list(
      names(mean_center),
      names(mean_center)
    )
  )

  compiled_original <- compiled
  mean_center_original <- mean_center
  mean_dispersion_original <- mean_dispersion

  invisible(
    rba_build_roi_robust_problem(
      compiled = compiled,
      mean_center = mean_center,
      mean_dispersion = mean_dispersion,
      mean_radius = 1,
      target = 0.04
    )
  )

  expect_identical(
    compiled,
    compiled_original
  )

  expect_identical(
    mean_center,
    mean_center_original
  )

  expect_identical(
    mean_dispersion,
    mean_dispersion_original
  )
})

test_that("maximum return builder creates a linear maximization problem", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    ),
    fully_invested = TRUE
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  expected_returns <- c(
    asset_a = 0.06,
    asset_b = 0.10
  )

  problem <- rba_build_roi_maximum_return_problem(
    compiled = compiled,
    expected_returns = expected_returns
  )

  expect_s3_class(
    problem$op,
    "OP"
  )

  expect_s3_class(
    ROI::objective(problem$op),
    "L_objective"
  )

  expect_true(
    ROI::maximum(problem$op)
  )

  expect_identical(
    problem$metadata$task,
    "maximum_decision_return"
  )

  expect_identical(
    problem$metadata$problem_type,
    "linear_program"
  )

  expect_null(
    problem$metadata$target
  )
})


test_that("maximum return objective acts only on weight variables", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    ),
    fully_invested = TRUE,
    reference_weights = c(
      asset_a = 0.60,
      asset_b = 0.40
    ),
    turnover_limit = 0.20
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  expected_returns <- c(
    asset_a = 0.06,
    asset_b = 0.10
  )

  problem <- rba_build_roi_maximum_return_problem(
    compiled = compiled,
    expected_returns = expected_returns
  )

  actual_objective <- ROI::as.L_objective(
    ROI::objective(problem$op)
  )

  actual_terms <- terms(
    actual_objective
  )

  expect_equal(
    as.matrix(actual_terms$L),
    matrix(
      c(
        0.06,
        0.10,
        0,
        0
      ),
      nrow = 1L
    )
  )
})


test_that("maximum return problem preserves portfolio constraints exactly", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    ),
    fully_invested = TRUE,
    lower_bounds = c(
      -0.20,
      0.10
    ),
    upper_bounds = c(
      0.80,
      0.90
    )
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  expected_returns <- c(
    asset_a = 0.05,
    asset_b = 0.09
  )

  problem <- rba_build_roi_maximum_return_problem(
    compiled = compiled,
    expected_returns = expected_returns
  )

  roi_base <- rba_build_roi_base(
    compiled
  )

  expect_true(
    ROI::equal(
      ROI::constraints(problem$op),
      roi_base$constraints
    )
  )

  expect_true(
    ROI::equal(
      ROI::bounds(problem$op),
      roi_base$bounds
    )
  )
})


test_that("maximum return problem preserves exact asset order", {
  constraints <- rba_constraints(
    assets = c(
      "asset_b",
      "asset_a"
    )
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  expect_no_error(
    rba_build_roi_maximum_return_problem(
      compiled = compiled,
      expected_returns = c(
        asset_b = 0.10,
        asset_a = 0.06
      )
    )
  )

  expect_error(
    rba_build_roi_maximum_return_problem(
      compiled = compiled,
      expected_returns = c(
        asset_a = 0.06,
        asset_b = 0.10
      )
    ),
    "exactly match"
  )
})


test_that("maximum return problem rejects invalid expected returns", {
  constraints <- rba_constraints(
    assets = 2L
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  expect_error(
    rba_build_roi_maximum_return_problem(
      compiled = compiled,
      expected_returns = c(
        0.05,
        Inf
      )
    ),
    "finite numeric vector"
  )

  expect_error(
    rba_build_roi_maximum_return_problem(
      compiled = compiled,
      expected_returns = 0.05
    ),
    "length 2"
  )
})


test_that("unnamed maximum return universe rejects named returns", {
  constraints <- rba_constraints(
    assets = 2L
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  expect_error(
    rba_build_roi_maximum_return_problem(
      compiled = compiled,
      expected_returns = c(
        asset_a = 0.05,
        asset_b = 0.08
      )
    ),
    "asset universe is unnamed"
  )
})


test_that("robust maximum return creates a conic maximization problem", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    ),
    fully_invested = TRUE
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  mean_center <- c(
    asset_a = 0.06,
    asset_b = 0.10
  )

  mean_dispersion <- matrix(
    c(
      0.04, 0.01,
      0.01, 0.09
    ),
    nrow = 2L,
    byrow = TRUE,
    dimnames = list(
      names(mean_center),
      names(mean_center)
    )
  )

  problem <- rba_build_roi_robust_maximum_return_problem(
    compiled = compiled,
    mean_center = mean_center,
    mean_dispersion = mean_dispersion,
    mean_radius = 1.25
  )

  expect_s3_class(
    problem$op,
    "OP"
  )

  expect_s3_class(
    ROI::constraints(problem$op),
    "C_constraint"
  )

  expect_true(
    ROI::maximum(problem$op)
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
})


test_that("robust maximum return objective matches worst-case mean", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    ),
    fully_invested = FALSE,
    reference_weights = c(
      asset_a = 0.50,
      asset_b = 0.50
    ),
    turnover_limit = 0.20
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  mean_center <- c(
    asset_a = 0.06,
    asset_b = 0.10
  )

  mean_dispersion <- diag(
    c(
      0.04,
      0.09
    )
  )

  dimnames(mean_dispersion) <- list(
    names(mean_center),
    names(mean_center)
  )

  problem <- rba_build_roi_robust_maximum_return_problem(
    compiled = compiled,
    mean_center = mean_center,
    mean_dispersion = mean_dispersion,
    mean_radius = 1.25
  )

  actual_objective <- ROI::as.L_objective(
    ROI::objective(problem$op)
  )

  actual_terms <- terms(
    actual_objective
  )

  expect_equal(
    as.matrix(actual_terms$L),
    matrix(
      c(
        0.06,
        0.10,
        0,
        0,
        -1.25
      ),
      nrow = 1L
    )
  )
})


test_that("robust maximum return contains no target constraint", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    ),
    fully_invested = TRUE
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  mean_center <- c(
    asset_a = 0.06,
    asset_b = 0.10
  )

  mean_dispersion <- diag(
    c(
      0.04,
      0.09
    )
  )

  dimnames(mean_dispersion) <- list(
    names(mean_center),
    names(mean_center)
  )

  problem <- rba_build_roi_robust_maximum_return_problem(
    compiled = compiled,
    mean_center = mean_center,
    mean_dispersion = mean_dispersion,
    mean_radius = 1.25
  )

  constraint_terms <- terms(
    ROI::constraints(problem$op)
  )

  expected_rows <- nrow(compiled$a_eq) +
    nrow(compiled$a_ineq) +
    compiled$metadata$n_assets +
    1L

  expect_equal(
    nrow(
      as.matrix(
        constraint_terms$L
      )
    ),
    expected_rows
  )
})


test_that("robust maximum return preserves turnover auxiliaries", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    ),
    fully_invested = TRUE,
    reference_weights = c(
      asset_a = 0.60,
      asset_b = 0.40
    ),
    turnover_limit = 0.15
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  mean_center <- c(
    asset_a = 0.05,
    asset_b = 0.09
  )

  mean_dispersion <- diag(
    c(
      0.04,
      0.08
    )
  )

  dimnames(mean_dispersion) <- list(
    names(mean_center),
    names(mean_center)
  )

  problem <- rba_build_roi_robust_maximum_return_problem(
    compiled = compiled,
    mean_center = mean_center,
    mean_dispersion = mean_dispersion,
    mean_radius = 1
  )

  expect_identical(
    problem$variables$role,
    c(
      "weight",
      "weight",
      "turnover_auxiliary",
      "turnover_auxiliary",
      "risk_auxiliary"
    )
  )

  expect_identical(
    problem$metadata$n_variables,
    5L
  )
})


test_that("zero robustness radius reduces robust objective to center return", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    ),
    fully_invested = TRUE
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  mean_center <- c(
    asset_a = 0.05,
    asset_b = 0.09
  )

  mean_dispersion <- diag(
    c(
      0.04,
      0.08
    )
  )

  dimnames(mean_dispersion) <- list(
    names(mean_center),
    names(mean_center)
  )

  problem <- rba_build_roi_robust_maximum_return_problem(
    compiled = compiled,
    mean_center = mean_center,
    mean_dispersion = mean_dispersion,
    mean_radius = 0
  )

  actual_objective <- ROI::as.L_objective(
    ROI::objective(problem$op)
  )

  actual_terms <- terms(
    actual_objective
  )

  expect_equal(
    as.matrix(actual_terms$L),
    matrix(
      c(
        0.05,
        0.09,
        0
      ),
      nrow = 1L
    )
  )
})


test_that("maximum return builders do not mutate inputs", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    )
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  expected_returns <- c(
    asset_a = 0.05,
    asset_b = 0.08
  )

  mean_dispersion <- matrix(
    c(
      0.04, 0.01,
      0.01, 0.06
    ),
    nrow = 2L,
    byrow = TRUE,
    dimnames = list(
      names(expected_returns),
      names(expected_returns)
    )
  )

  compiled_original <- compiled
  returns_original <- expected_returns
  dispersion_original <- mean_dispersion

  invisible(
    rba_build_roi_maximum_return_problem(
      compiled = compiled,
      expected_returns = expected_returns
    )
  )

  invisible(
    rba_build_roi_robust_maximum_return_problem(
      compiled = compiled,
      mean_center = expected_returns,
      mean_dispersion = mean_dispersion,
      mean_radius = 1
    )
  )

  expect_identical(
    compiled,
    compiled_original
  )

  expect_identical(
    expected_returns,
    returns_original
  )

  expect_identical(
    mean_dispersion,
    dispersion_original
  )
})

test_that("ROI solver must be explicitly specified", {
  expect_error(
    rba_validate_roi_solver(
      NULL
    ),
    "single non-empty character"
  )

  expect_error(
    rba_validate_roi_solver(
      ""
    ),
    "single non-empty character"
  )

  expect_error(
    rba_validate_roi_solver(
      c(
        "solver_a",
        "solver_b"
      )
    ),
    "single non-empty character"
  )

  expect_no_error(
    rba_validate_roi_solver(
      "solver_a"
    )
  )
})


test_that("solver layer rejects unavailable solvers", {
  constraints <- rba_constraints(
    assets = 2L
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  problem <- rba_build_roi_maximum_return_problem(
    compiled = compiled,
    expected_returns = c(
      0.05,
      0.08
    )
  )

  testthat::local_mocked_bindings(
    rba_roi_require_solver = function(solver) {
      FALSE
    }
  )

  expect_error(
    rba_solve_roi_problem(
      problem = problem,
      solver = "missing_solver"
    ),
    class = "rba_solver_unavailable"
  )
})


test_that("solver layer rejects incompatible registered solvers", {
  constraints <- rba_constraints(
    assets = 2L
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  problem <- rba_build_roi_maximum_return_problem(
    compiled = compiled,
    expected_returns = c(
      0.05,
      0.08
    )
  )

  testthat::local_mocked_bindings(
    rba_roi_require_solver = function(solver) {
      TRUE
    },
    rba_roi_applicable_solvers = function(op) {
      "other_solver"
    }
  )

  expect_error(
    rba_solve_roi_problem(
      problem = problem,
      solver = "requested_solver"
    ),
    class = "rba_solver_not_applicable"
  )
})


test_that("solver layer forwards solver and control unchanged", {
  constraints <- rba_constraints(
    assets = 2L
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  problem <- rba_build_roi_maximum_return_problem(
    compiled = compiled,
    expected_returns = c(
      0.05,
      0.08
    )
  )

  captured <- new.env(
    parent = emptyenv()
  )

  fake_raw_solution <- structure(
    list(),
    class = "fake_roi_solution"
  )

  testthat::local_mocked_bindings(
    rba_roi_require_solver = function(solver) {
      TRUE
    },
    rba_roi_applicable_solvers = function(op) {
      "mock_solver"
    },
    rba_roi_solve = function(
    op,
    solver,
    control
    ) {
      captured$solver <- solver
      captured$control <- control

      fake_raw_solution
    },
    rba_roi_solution = function(
    x,
    type
    ) {
      switch(
        type,
        status = list(
          code = 0L,
          msg = list(
            symbol = "MOCK_OPTIMAL",
            message = "Optimal solution."
          )
        ),
        status_code = 0L,
        primal = c(
          0.4,
          0.6
        ),
        objval = 0.068,
        msg = list(
          detail = "mock"
        )
      )
    }
  )

  result <- rba_solve_roi_problem(
    problem = problem,
    solver = "mock_solver",
    control = list(
      tolerance = 1e-7
    )
  )

  expect_identical(
    captured$solver,
    "mock_solver"
  )

  expect_identical(
    captured$control,
    list(
      tolerance = 1e-7
    )
  )

  expect_identical(
    result$status,
    "optimal"
  )
})


test_that("successful ROI solution is standardized", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b"
    )
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  problem <- rba_build_roi_maximum_return_problem(
    compiled = compiled,
    expected_returns = c(
      asset_a = 0.05,
      asset_b = 0.08
    )
  )

  raw_solution <- structure(
    list(),
    class = "fake_roi_solution"
  )

  testthat::local_mocked_bindings(
    rba_roi_solution = function(
    x,
    type
    ) {
      switch(
        type,
        status = list(
          code = 0L,
          msg = list(
            symbol = "MOCK_OPTIMAL",
            message = "Optimal solution."
          )
        ),
        status_code = 0L,
        primal = c(
          asset_a = 0.25,
          asset_b = 0.75
        ),
        objval = 0.0725,
        msg = list(
          solver_message = "ok"
        )
      )
    }
  )

  result <- rba_standardize_roi_solution(
    raw_solution = raw_solution,
    problem = problem,
    solver = "mock_solver"
  )

  expect_identical(
    result$status,
    "optimal"
  )

  expect_equal(
    result$solution,
    c(
      0.25,
      0.75
    )
  )

  expect_false(
    isTRUE(
      any(names(result$solution) != "")
    )
  )

  expect_equal(
    result$objective_value,
    0.0725
  )

  expect_identical(
    result$solver,
    "mock_solver"
  )

  expect_identical(
    result$raw,
    raw_solution
  )
})


test_that("non-optimal ROI solutions do not expose primal values", {
  constraints <- rba_constraints(
    assets = 2L
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  problem <- rba_build_roi_maximum_return_problem(
    compiled = compiled,
    expected_returns = c(
      0.05,
      0.08
    )
  )

  raw_solution <- structure(
    list(),
    class = "fake_roi_solution"
  )

  testthat::local_mocked_bindings(
    rba_roi_solution = function(
    x,
    type
    ) {
      switch(
        type,
        status = list(
          code = 1L,
          msg = list(
            symbol = "SCS_INFEASIBLE",
            message = "SCS_INFEASIBLE"
          )
        ),
        status_code = 1L,
        msg = list(
          detail = "infeasible"
        ),
        stop(
          "Primal solution must not be requested."
        )
      )
    }
  )

  result <- rba_standardize_roi_solution(
    raw_solution = raw_solution,
    problem = problem,
    solver = "scs"
  )

  expect_identical(
    result$status,
    "infeasible"
  )

  expect_null(
    result$solution
  )

  expect_true(
    is.na(result$objective_value)
  )
})


test_that("ROI status normalization distinguishes economic terminations", {
  make_status <- function(symbol) {
    list(
      code = 1L,
      msg = list(
        symbol = symbol,
        message = symbol
      )
    )
  }

  expect_identical(
    rba_normalize_roi_status(
      raw_status = make_status(
        "SCS_UNBOUNDED"
      ),
      status_code = 1L
    ),
    "unbounded"
  )

  expect_identical(
    rba_normalize_roi_status(
      raw_status = make_status(
        "ECOS_DINF"
      ),
      status_code = 1L
    ),
    "unbounded"
  )

  expect_identical(
    rba_normalize_roi_status(
      raw_status = make_status(
        "SCS_INFEASIBLE"
      ),
      status_code = 1L
    ),
    "infeasible"
  )

  expect_identical(
    rba_normalize_roi_status(
      raw_status = make_status(
        "ECOS_PINF"
      ),
      status_code = 1L
    ),
    "infeasible"
  )

  expect_identical(
    rba_normalize_roi_status(
      raw_status = make_status(
        "ECOS_MAXIT"
      ),
      status_code = 1L
    ),
    "iteration_limit"
  )

  expect_identical(
    rba_normalize_roi_status(
      raw_status = make_status(
        "ECOS_NUMERICS"
      ),
      status_code = 1L
    ),
    "numerical_failure"
  )

  expect_identical(
    rba_normalize_roi_status(
      raw_status = make_status(
        "UNRECOGNIZED_STATUS"
      ),
      status_code = 1L
    ),
    "unknown"
  )
})


test_that("ROI success always dominates raw status wording", {
  raw_status <- list(
    code = 0L,
    msg = list(
      symbol = "SOLVED_INACCURATE",
      message = "Optimal solution found with reduced accuracy."
    )
  )

  expect_identical(
    rba_normalize_roi_status(
      raw_status = raw_status,
      status_code = 0L
    ),
    "optimal"
  )
})


test_that("invalid successful primal solution is rejected", {
  constraints <- rba_constraints(
    assets = 2L
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  problem <- rba_build_roi_maximum_return_problem(
    compiled = compiled,
    expected_returns = c(
      0.05,
      0.08
    )
  )

  raw_solution <- structure(
    list(),
    class = "fake_roi_solution"
  )

  testthat::local_mocked_bindings(
    rba_roi_solution = function(
    x,
    type
    ) {
      switch(
        type,
        status = list(
          code = 0L,
          msg = list(
            symbol = "MOCK_OPTIMAL",
            message = "Optimal."
          )
        ),
        status_code = 0L,
        primal = c(
          1
        ),
        objval = 0.08,
        msg = NULL
      )
    }
  )

  expect_error(
    rba_standardize_roi_solution(
      raw_solution = raw_solution,
      problem = problem,
      solver = "mock_solver"
    ),
    class = "rba_solver_invalid_solution"
  )
})


test_that("weight extraction ignores all auxiliary variables", {
  constraints <- rba_constraints(
    assets = c(
      "asset_b",
      "asset_a"
    ),
    reference_weights = c(
      asset_b = 0.60,
      asset_a = 0.40
    ),
    turnover_limit = 0.20
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  mean_center <- c(
    asset_b = 0.08,
    asset_a = 0.05
  )

  mean_dispersion <- diag(
    c(
      0.04,
      0.06
    )
  )

  dimnames(mean_dispersion) <- list(
    names(mean_center),
    names(mean_center)
  )

  problem <- rba_build_roi_robust_problem(
    compiled = compiled,
    mean_center = mean_center,
    mean_dispersion = mean_dispersion,
    mean_radius = 1,
    target = 0.03
  )

  result <- list(
    status = "optimal",
    solution = c(
      0.55,
      0.45,
      0.05,
      0.05,
      0.12
    )
  )

  weights <- rba_extract_roi_weights(
    result = result,
    problem = problem
  )

  expect_identical(
    weights,
    c(
      asset_b = 0.55,
      asset_a = 0.45
    )
  )
})


test_that("weight extraction preserves unnamed universes", {
  constraints <- rba_constraints(
    assets = 2L
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  problem <- rba_build_roi_maximum_return_problem(
    compiled = compiled,
    expected_returns = c(
      0.05,
      0.08
    )
  )

  result <- list(
    status = "optimal",
    solution = c(
      0.30,
      0.70
    )
  )

  weights <- rba_extract_roi_weights(
    result = result,
    problem = problem
  )

  expect_equal(
    weights,
    c(
      0.30,
      0.70
    )
  )

  expect_null(
    names(weights)
  )
})


test_that("weights cannot be extracted from non-optimal solutions", {
  constraints <- rba_constraints(
    assets = 2L
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  problem <- rba_build_roi_maximum_return_problem(
    compiled = compiled,
    expected_returns = c(
      0.05,
      0.08
    )
  )

  result <- list(
    status = "infeasible",
    solution = NULL
  )

  expect_error(
    rba_extract_roi_weights(
      result = result,
      problem = problem
    ),
    class = "rba_solver_nonoptimal"
  )
})

test_that("quadratic maximum-return builder has zero Hessian", {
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

  expect_s3_class(
    problem$op,
    "OP"
  )

  expect_s3_class(
    ROI::objective(problem$op),
    "Q_objective"
  )

  expect_true(
    ROI::maximum(problem$op)
  )

  expect_identical(
    problem$metadata$task,
    "maximum_decision_return"
  )

  expect_identical(
    problem$metadata$problem_type,
    "quadratic_program"
  )

  expect_null(
    problem$metadata$target
  )

  objective <- ROI::as.Q_objective(
    ROI::objective(problem$op)
  )

  actual_terms <- terms(
    objective
  )

  expected_objective <- ROI::Q_objective(
    Q = matrix(
      0,
      nrow = 2L,
      ncol = 2L
    ),
    L = unname(
      expected_returns
    ),
    names = asset_names
  )

  expected_terms <- terms(
    expected_objective
  )

  expect_true(
    ROI::equal(
      actual_terms$Q,
      expected_terms$Q
    )
  )

  expect_true(
    ROI::equal(
      actual_terms$L,
      expected_terms$L
    )
  )

  expect_identical(
    actual_terms$names,
    expected_terms$names
  )
})

test_that("quadratic maximum return leaves turnover auxiliaries unpenalized", {
  asset_names <- c(
    "asset_a",
    "asset_b"
  )

  constraints <- rba_constraints(
    assets = asset_names,
    fully_invested = TRUE,
    long_only = TRUE,
    reference_weights = c(
      asset_a = 0.60,
      asset_b = 0.40
    ),
    turnover_limit = 0.20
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

  actual_objective <- ROI::as.Q_objective(
    ROI::objective(problem$op)
  )

  expected_objective <- ROI::Q_objective(
    Q = matrix(
      0,
      nrow = 4L,
      ncol = 4L
    ),
    L = c(
      0.05,
      0.08,
      0,
      0
    ),
    names = names(
      compiled$lower
    )
  )

  actual_terms <- terms(
    actual_objective
  )

  expected_terms <- terms(
    expected_objective
  )

  expect_true(
    ROI::equal(
      actual_terms$Q,
      expected_terms$Q
    )
  )

  expect_true(
    ROI::equal(
      actual_terms$L,
      expected_terms$L
    )
  )

  expect_identical(
    actual_terms$names,
    expected_terms$names
  )
})
