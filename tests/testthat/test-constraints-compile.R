make_compile_constraints <- function(
    fully_invested = TRUE,
    named = TRUE
) {
  assets <- if (named) {
    c(
      "asset_a",
      "asset_b",
      "asset_c"
    )
  } else {
    3L
  }

  rba_constraints(
    assets = assets,
    fully_invested = fully_invested,
    long_only = TRUE,
    lower_bounds = c(
      0.10,
      0.20,
      0.10
    ),
    upper_bounds = c(
      0.50,
      0.60,
      0.70
    )
  )
}


test_that("rba_compile_constraints requires rba_constraints", {
  expect_error(
    rba_compile_constraints(
      list()
    ),
    "`constraints` must be an <rba_constraints> object"
  )
})


test_that("compiled constraints have the expected structure", {
  constraints <- make_compile_constraints()

  compiled <- rba_compile_constraints(
    constraints
  )

  expect_s3_class(
    compiled,
    "rba_compiled_constraints"
  )

  expect_named(
    compiled,
    c(
      "lower",
      "upper",
      "a_eq",
      "b_eq",
      "a_ineq",
      "b_ineq",
      "variables",
      "metadata"
    )
  )
})


test_that("compilation without turnover uses one variable per asset", {
  constraints <- make_compile_constraints()

  compiled <- rba_compile_constraints(
    constraints
  )

  expect_identical(
    compiled$metadata$n_assets,
    3L
  )

  expect_identical(
    compiled$metadata$n_variables,
    3L
  )

  expect_false(
    compiled$metadata$has_turnover
  )

  expect_identical(
    compiled$metadata$representation,
    "linear_constraints"
  )
})


test_that("compiled bounds reproduce effective portfolio bounds exactly", {
  constraints <- make_compile_constraints()

  compiled <- rba_compile_constraints(
    constraints
  )

  expect_identical(
    compiled$lower,
    constraints$lower_bounds
  )

  expect_identical(
    compiled$upper,
    constraints$upper_bounds
  )
})


test_that("fully invested compilation creates one budget equality", {
  constraints <- make_compile_constraints(
    fully_invested = TRUE
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  expect_identical(
    dim(compiled$a_eq),
    c(1L, 3L)
  )

  expect_equal(
    unname(compiled$a_eq),
    matrix(
      1,
      nrow = 1L,
      ncol = 3L
    )
  )

  expect_identical(
    rownames(compiled$a_eq),
    "fully_invested"
  )

  expect_identical(
    colnames(compiled$a_eq),
    constraints$asset_names
  )

  expect_identical(
    compiled$b_eq,
    c(
      fully_invested = 1
    )
  )

  expect_identical(
    compiled$metadata$n_equalities,
    1L
  )
})


test_that("budget equality represents sum of portfolio weights", {
  constraints <- make_compile_constraints(
    fully_invested = TRUE
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  weights <- c(
    asset_a = 0.20,
    asset_b = 0.30,
    asset_c = 0.50
  )

  lhs <- drop(
    compiled$a_eq %*% weights
  )

  expect_equal(
    lhs,
    compiled$b_eq
  )

  invalid_weights <- c(
    asset_a = 0.20,
    asset_b = 0.30,
    asset_c = 0.40
  )

  invalid_lhs <- drop(
    compiled$a_eq %*% invalid_weights
  )

  expect_false(
    isTRUE(
      all.equal(
        unname(invalid_lhs),
        unname(compiled$b_eq)
      )
    )
  )
})


test_that("non-fully-invested compilation has zero equality rows", {
  constraints <- make_compile_constraints(
    fully_invested = FALSE
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  expect_identical(
    dim(compiled$a_eq),
    c(0L, 3L)
  )

  expect_identical(
    compiled$b_eq,
    numeric(0)
  )

  expect_identical(
    compiled$metadata$n_equalities,
    0L
  )
})


test_that("compilation without turnover has zero inequality rows", {
  constraints <- make_compile_constraints()

  compiled <- rba_compile_constraints(
    constraints
  )

  expect_identical(
    dim(compiled$a_ineq),
    c(0L, 3L)
  )

  expect_identical(
    compiled$b_ineq,
    numeric(0)
  )

  expect_identical(
    compiled$metadata$n_inequalities,
    0L
  )
})


test_that("compiled variables identify portfolio weights", {
  constraints <- make_compile_constraints()

  compiled <- rba_compile_constraints(
    constraints
  )

  expect_named(
    compiled$variables,
    c(
      "index",
      "role",
      "asset"
    )
  )

  expect_identical(
    compiled$variables$index,
    1:3
  )

  expect_identical(
    compiled$variables$role,
    rep(
      "weight",
      3
    )
  )

  expect_identical(
    compiled$variables$asset,
    constraints$asset_names
  )
})


test_that("unnamed asset universes remain unnamed after compilation", {
  constraints <- make_compile_constraints(
    named = FALSE
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  expect_null(
    names(compiled$lower)
  )

  expect_null(
    names(compiled$upper)
  )

  expect_null(
    colnames(compiled$a_eq)
  )

  expect_null(
    colnames(compiled$a_ineq)
  )

  expect_true(
    all(
      is.na(compiled$variables$asset)
    )
  )
})


test_that("named asset order is preserved through compilation", {
  constraints <- rba_constraints(
    assets = c(
      "asset_c",
      "asset_a",
      "asset_b"
    ),
    long_only = TRUE,
    upper_bounds = c(
      asset_c = 0.50,
      asset_a = 0.60,
      asset_b = 0.70
    )
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  expect_identical(
    names(compiled$lower),
    c(
      "asset_c",
      "asset_a",
      "asset_b"
    )
  )

  expect_identical(
    names(compiled$upper),
    c(
      "asset_c",
      "asset_a",
      "asset_b"
    )
  )

  expect_identical(
    colnames(compiled$a_eq),
    c(
      "asset_c",
      "asset_a",
      "asset_b"
    )
  )

  expect_identical(
    compiled$variables$asset,
    c(
      "asset_c",
      "asset_a",
      "asset_b"
    )
  )
})


test_that("compiled bounds correctly classify admissible portfolios", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b",
      "asset_c"
    ),
    fully_invested = TRUE,
    long_only = TRUE,
    lower_bounds = c(
      asset_a = 0.10,
      asset_b = 0.20,
      asset_c = 0.10
    ),
    upper_bounds = c(
      asset_a = 0.50,
      asset_b = 0.60,
      asset_c = 0.70
    )
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  feasible <- c(
    asset_a = 0.20,
    asset_b = 0.30,
    asset_c = 0.50
  )

  expect_true(
    all(feasible >= compiled$lower)
  )

  expect_true(
    all(feasible <= compiled$upper)
  )

  expect_equal(
    drop(compiled$a_eq %*% feasible),
    compiled$b_eq
  )

  below_lower <- c(
    asset_a = 0.05,
    asset_b = 0.35,
    asset_c = 0.60
  )

  expect_false(
    all(below_lower >= compiled$lower)
  )

  above_upper <- c(
    asset_a = 0.10,
    asset_b = 0.65,
    asset_c = 0.25
  )

  expect_false(
    all(above_upper <= compiled$upper)
  )
})


test_that("long-only is represented through effective lower bounds", {
  constraints <- rba_constraints(
    assets = 3L,
    fully_invested = TRUE,
    long_only = TRUE
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  expect_identical(
    compiled$lower,
    rep(0, 3)
  )

  expect_identical(
    compiled$upper,
    rep(Inf, 3)
  )
})


test_that("short positions remain available when lower bounds permit them", {
  constraints <- rba_constraints(
    assets = 3L,
    fully_invested = TRUE,
    long_only = FALSE
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  expect_identical(
    compiled$lower,
    rep(-Inf, 3)
  )

  expect_identical(
    compiled$upper,
    rep(Inf, 3)
  )
})


test_that("compilation is equivariant to simultaneous asset permutation", {
  original <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b",
      "asset_c"
    ),
    fully_invested = TRUE,
    long_only = TRUE,
    lower_bounds = c(
      asset_a = 0.10,
      asset_b = 0.20,
      asset_c = 0.05
    ),
    upper_bounds = c(
      asset_a = 0.50,
      asset_b = 0.60,
      asset_c = 0.70
    )
  )

  permutation <- c(
    3L,
    1L,
    2L
  )

  permuted <- rba_constraints(
    assets = original$asset_names[
      permutation
    ],
    fully_invested = original$fully_invested,
    long_only = original$long_only,
    lower_bounds = original$lower_bounds[
      permutation
    ],
    upper_bounds = original$upper_bounds[
      permutation
    ]
  )

  original_compiled <- rba_compile_constraints(
    original
  )

  permuted_compiled <- rba_compile_constraints(
    permuted
  )

  expect_equal(
    unname(permuted_compiled$lower),
    unname(
      original_compiled$lower[
        permutation
      ]
    )
  )

  expect_equal(
    unname(permuted_compiled$upper),
    unname(
      original_compiled$upper[
        permutation
      ]
    )
  )

  expect_equal(
    unname(permuted_compiled$a_eq),
    unname(
      original_compiled$a_eq[
        ,
        permutation,
        drop = FALSE
      ]
    )
  )

  expect_identical(
    permuted_compiled$variables$asset,
    original_compiled$variables$asset[
      permutation
    ]
  )
})


test_that("turnover is never silently omitted during compilation", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b",
      "asset_c"
    ),
    long_only = TRUE,
    reference_weights = c(
      asset_a = 0.40,
      asset_b = 0.35,
      asset_c = 0.25
    ),
    turnover_limit = 0.10
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  expect_true(
    compiled$metadata$has_turnover
  )

  expect_identical(
    compiled$metadata$n_assets,
    3L
  )

  expect_identical(
    compiled$metadata$n_variables,
    6L
  )

  expect_identical(
    compiled$metadata$n_inequalities,
    7L
  )

  expect_identical(
    compiled$variables$role,
    c(
      rep("weight", 3),
      rep("turnover_auxiliary", 3)
    )
  )

  expect_identical(
    nrow(compiled$a_ineq),
    2L * constraints$metadata$n_assets + 1L
  )
})

test_that("constraint compilation does not mutate its input", {
  constraints <- make_compile_constraints()

  constraints_before <- constraints

  rba_compile_constraints(
    constraints
  )

  expect_identical(
    constraints,
    constraints_before
  )
})

make_compile_turnover_constraints <- function(
    fully_invested = TRUE,
    named = TRUE,
    turnover_limit = 0.20
) {
  assets <- if (named) {
    c(
      "asset_a",
      "asset_b"
    )
  } else {
    2L
  }

  reference_weights <- if (named) {
    c(
      asset_a = 0.60,
      asset_b = 0.40
    )
  } else {
    c(
      0.60,
      0.40
    )
  }

  rba_constraints(
    assets = assets,
    fully_invested = fully_invested,
    long_only = TRUE,
    upper_bounds = 0.90,
    reference_weights = reference_weights,
    turnover_limit = turnover_limit
  )
}


compiled_candidate_is_feasible <- function(
    compiled,
    candidate,
    tolerance = 1e-12
) {
  bounds_feasible <- all(
    candidate >= compiled$lower - tolerance
  ) &&
    all(
      candidate <= compiled$upper + tolerance
    )

  equality_feasible <- if (
    nrow(compiled$a_eq) == 0L
  ) {
    TRUE
  } else {
    all(
      abs(
        drop(
          compiled$a_eq %*% candidate
        ) -
          compiled$b_eq
      ) <= tolerance
    )
  }

  inequality_feasible <- if (
    nrow(compiled$a_ineq) == 0L
  ) {
    TRUE
  } else {
    all(
      drop(
        compiled$a_ineq %*% candidate
      ) <=
        compiled$b_ineq +
        tolerance
    )
  }

  bounds_feasible &&
    equality_feasible &&
    inequality_feasible
}


test_that("turnover compilation doubles the decision dimension", {
  constraints <- make_compile_turnover_constraints()

  compiled <- rba_compile_constraints(
    constraints
  )

  expect_identical(
    compiled$metadata$n_assets,
    2L
  )

  expect_identical(
    compiled$metadata$n_variables,
    4L
  )

  expect_true(
    compiled$metadata$has_turnover
  )
})


test_that("turnover variables follow weights in the augmented vector", {
  constraints <- make_compile_turnover_constraints()

  compiled <- rba_compile_constraints(
    constraints
  )

  expect_identical(
    compiled$variables$index,
    1:4
  )

  expect_identical(
    compiled$variables$role,
    c(
      "weight",
      "weight",
      "turnover_auxiliary",
      "turnover_auxiliary"
    )
  )

  expect_identical(
    compiled$variables$asset,
    c(
      "asset_a",
      "asset_b",
      "asset_a",
      "asset_b"
    )
  )
})


test_that("turnover compilation gives auxiliaries non-negative bounds", {
  constraints <- make_compile_turnover_constraints()

  compiled <- rba_compile_constraints(
    constraints
  )

  expect_equal(
    unname(compiled$lower),
    c(
      0,
      0,
      0,
      0
    )
  )

  expect_equal(
    unname(compiled$upper),
    c(
      0.90,
      0.90,
      Inf,
      Inf
    )
  )
})


test_that("turnover augmented variable names distinguish roles", {
  constraints <- make_compile_turnover_constraints()

  compiled <- rba_compile_constraints(
    constraints
  )

  expected_names <- c(
    "weight::asset_a",
    "weight::asset_b",
    "turnover_auxiliary::asset_a",
    "turnover_auxiliary::asset_b"
  )

  expect_identical(
    names(compiled$lower),
    expected_names
  )

  expect_identical(
    names(compiled$upper),
    expected_names
  )

  expect_identical(
    colnames(compiled$a_eq),
    expected_names
  )

  expect_identical(
    colnames(compiled$a_ineq),
    expected_names
  )
})


test_that("budget equality excludes turnover auxiliaries", {
  constraints <- make_compile_turnover_constraints(
    fully_invested = TRUE
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  expect_equal(
    unname(compiled$a_eq),
    matrix(
      c(
        1,
        1,
        0,
        0
      ),
      nrow = 1L
    )
  )

  expect_identical(
    compiled$b_eq,
    c(
      fully_invested = 1
    )
  )
})


test_that("turnover inequalities reproduce the exact augmented form", {
  constraints <- make_compile_turnover_constraints(
    turnover_limit = 0.20
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  expected_a_ineq <- matrix(
    c(
      1,  0, -1,  0,
      0,  1,  0, -1,
      -1,  0, -1,  0,
      0, -1,  0, -1,
      0,  0,  1,  1
    ),
    nrow = 5L,
    byrow = TRUE
  )

  expected_b_ineq <- c(
    0.60,
    0.40,
    -0.60,
    -0.40,
    0.40
  )

  expect_equal(
    unname(compiled$a_ineq),
    expected_a_ineq
  )

  expect_equal(
    unname(compiled$b_ineq),
    expected_b_ineq
  )

  expect_identical(
    compiled$metadata$n_inequalities,
    5L
  )
})


test_that("turnover compilation creates two inequalities per asset plus limit", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b",
      "asset_c"
    ),
    long_only = TRUE,
    reference_weights = c(
      asset_a = 0.40,
      asset_b = 0.35,
      asset_c = 0.25
    ),
    turnover_limit = 0.10
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  expect_identical(
    dim(compiled$a_ineq),
    c(7L, 6L)
  )

  expect_identical(
    length(compiled$b_ineq),
    7L
  )

  expect_identical(
    compiled$metadata$n_inequalities,
    7L
  )
})


test_that("absolute deviations provide a feasible auxiliary representation", {
  constraints <- make_compile_turnover_constraints(
    turnover_limit = 0.20
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  weights <- c(
    0.50,
    0.50
  )

  reference <- unname(
    constraints$turnover$reference_weights
  )

  auxiliaries <- abs(
    weights - reference
  )

  candidate <- c(
    weights,
    auxiliaries
  )

  expect_equal(
    0.5 * sum(auxiliaries),
    0.10
  )

  expect_true(
    compiled_candidate_is_feasible(
      compiled,
      candidate
    )
  )
})


test_that("turnover auxiliaries may exceed exact absolute deviations", {
  constraints <- make_compile_turnover_constraints(
    turnover_limit = 0.20
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  weights <- c(
    0.55,
    0.45
  )

  auxiliaries <- c(
    0.08,
    0.08
  )

  candidate <- c(
    weights,
    auxiliaries
  )

  expect_true(
    all(
      auxiliaries >=
        abs(
          weights -
            unname(
              constraints$turnover$reference_weights
            )
        )
    )
  )

  expect_true(
    compiled_candidate_is_feasible(
      compiled,
      candidate
    )
  )
})


test_that("auxiliaries smaller than absolute deviations are infeasible", {
  constraints <- make_compile_turnover_constraints(
    turnover_limit = 0.20
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  weights <- c(
    0.50,
    0.50
  )

  auxiliaries <- c(
    0.05,
    0.10
  )

  candidate <- c(
    weights,
    auxiliaries
  )

  expect_false(
    compiled_candidate_is_feasible(
      compiled,
      candidate
    )
  )
})


test_that("portfolio above turnover limit violates augmented formulation", {
  constraints <- make_compile_turnover_constraints(
    turnover_limit = 0.15
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  weights <- c(
    0.80,
    0.20
  )

  reference <- unname(
    constraints$turnover$reference_weights
  )

  auxiliaries <- abs(
    weights - reference
  )

  candidate <- c(
    weights,
    auxiliaries
  )

  expect_gt(
    0.5 * sum(
      abs(
        weights - reference
      )
    ),
    constraints$turnover$limit
  )

  expect_false(
    compiled_candidate_is_feasible(
      compiled,
      candidate
    )
  )

  turnover_row <- nrow(
    compiled$a_ineq
  )

  expect_gt(
    drop(
      compiled$a_ineq[
        turnover_row,
        ,
        drop = FALSE
      ] %*% candidate
    ),
    compiled$b_ineq[[turnover_row]]
  )
})


test_that("compiled turnover is equivalent to half L1 on a portfolio grid", {
  constraints <- make_compile_turnover_constraints(
    turnover_limit = 0.15
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  reference <- unname(
    constraints$turnover$reference_weights
  )

  weight_a <- seq(
    0,
    1,
    by = 0.05
  )

  for (value in weight_a) {
    weights <- c(
      value,
      1 - value
    )

    auxiliaries <- abs(
      weights - reference
    )

    candidate <- c(
      weights,
      auxiliaries
    )

    half_l1_feasible <- (
      0.5 *
        sum(
          abs(
            weights - reference
          )
        )
    ) <= constraints$turnover$limit + 1e-12

    compiled_feasible <- compiled_candidate_is_feasible(
      compiled,
      candidate
    )

    expect_identical(
      compiled_feasible,
      half_l1_feasible
    )
  }
})


test_that("zero turnover fixes portfolio at the reference weights", {
  constraints <- make_compile_turnover_constraints(
    turnover_limit = 0
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  reference <- unname(
    constraints$turnover$reference_weights
  )

  reference_candidate <- c(
    reference,
    0,
    0
  )

  expect_true(
    compiled_candidate_is_feasible(
      compiled,
      reference_candidate
    )
  )

  different_weights <- c(
    0.61,
    0.39
  )

  different_candidate <- c(
    different_weights,
    abs(
      different_weights -
        reference
    )
  )

  expect_false(
    compiled_candidate_is_feasible(
      compiled,
      different_candidate
    )
  )
})


test_that("turnover works without fully invested constraint", {
  constraints <- rba_constraints(
    assets = 2L,
    fully_invested = FALSE,
    long_only = TRUE,
    reference_weights = c(
      0.30,
      0.20
    ),
    turnover_limit = 0.10
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  weights <- c(
    0.40,
    0.30
  )

  reference <- constraints$turnover$reference_weights

  candidate <- c(
    weights,
    abs(
      weights - reference
    )
  )

  expect_identical(
    dim(compiled$a_eq),
    c(0L, 4L)
  )

  expect_equal(
    0.5 *
      sum(
        abs(
          weights - reference
        )
      ),
    0.10
  )

  expect_true(
    compiled_candidate_is_feasible(
      compiled,
      candidate
    )
  )
})


test_that("unnamed turnover constraints remain unnamed after compilation", {
  constraints <- make_compile_turnover_constraints(
    named = FALSE
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  expect_null(
    names(compiled$lower)
  )

  expect_null(
    names(compiled$upper)
  )

  expect_null(
    colnames(compiled$a_eq)
  )

  expect_null(
    colnames(compiled$a_ineq)
  )

  expect_identical(
    compiled$variables$role,
    c(
      "weight",
      "weight",
      "turnover_auxiliary",
      "turnover_auxiliary"
    )
  )

  expect_true(
    all(
      is.na(
        compiled$variables$asset
      )
    )
  )
})


test_that("turnover compilation preserves simultaneous asset permutation", {
  original <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b",
      "asset_c"
    ),
    fully_invested = TRUE,
    long_only = TRUE,
    upper_bounds = c(
      asset_a = 0.60,
      asset_b = 0.70,
      asset_c = 0.80
    ),
    reference_weights = c(
      asset_a = 0.40,
      asset_b = 0.35,
      asset_c = 0.25
    ),
    turnover_limit = 0.15
  )

  permutation <- c(
    3L,
    1L,
    2L
  )

  permuted <- rba_constraints(
    assets = original$asset_names[
      permutation
    ],
    fully_invested = original$fully_invested,
    long_only = original$long_only,
    upper_bounds = original$upper_bounds[
      permutation
    ],
    reference_weights =
      original$turnover$reference_weights[
        permutation
      ],
    turnover_limit = original$turnover$limit
  )

  original_compiled <- rba_compile_constraints(
    original
  )

  permuted_compiled <- rba_compile_constraints(
    permuted
  )

  n_assets <- original$metadata$n_assets

  column_permutation <- c(
    permutation,
    n_assets + permutation
  )

  row_permutation <- c(
    permutation,
    n_assets + permutation,
    2L * n_assets + 1L
  )

  expect_equal(
    unname(permuted_compiled$lower),
    unname(
      original_compiled$lower[
        column_permutation
      ]
    )
  )

  expect_equal(
    unname(permuted_compiled$upper),
    unname(
      original_compiled$upper[
        column_permutation
      ]
    )
  )

  expect_equal(
    unname(permuted_compiled$a_eq),
    unname(
      original_compiled$a_eq[
        ,
        column_permutation,
        drop = FALSE
      ]
    )
  )

  expect_equal(
    unname(permuted_compiled$a_ineq),
    unname(
      original_compiled$a_ineq[
        row_permutation,
        column_permutation,
        drop = FALSE
      ]
    )
  )

  expect_equal(
    unname(permuted_compiled$b_ineq),
    unname(
      original_compiled$b_ineq[
        row_permutation
      ]
    )
  )

  expect_identical(
    permuted_compiled$variables$asset,
    c(
      original$asset_names[
        permutation
      ],
      original$asset_names[
        permutation
      ]
    )
  )
})


test_that("turnover compilation does not mutate constraints", {
  constraints <- make_compile_turnover_constraints()

  constraints_before <- constraints

  rba_compile_constraints(
    constraints
  )

  expect_identical(
    constraints,
    constraints_before
  )
})
