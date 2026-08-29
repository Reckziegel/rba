make_public_frontier_fit <- function(
    assets = c("asset_a", "asset_b")
) {
  structure(
    list(
      posterior = list(
        mean = stats::setNames(
          rep(0, length(assets)),
          assets
        )
      )
    ),
    class = "rba_fit"
  )
}


make_public_frontier_constraints <- function(
    assets = c("asset_a", "asset_b")
) {
  structure(
    list(
      asset_names = assets,
      metadata = list(
        n_assets = length(assets)
      )
    ),
    class = "rba_constraints"
  )
}


make_public_frontier_robustness <- function() {
  structure(
    list(),
    class = "rba_robustness"
  )
}


make_public_frontier_specifications <- function() {
  list(
    sample = list(
      model = "sample",
      problem_family = "mean_variance"
    ),
    bayesian = list(
      model = "bayesian",
      problem_family = "mean_variance"
    ),
    robust = list(
      model = "robust",
      problem_family = "robust"
    )
  )
}


make_public_frontier_evaluation <- function(
    model,
    target,
    variance = 0.01
) {
  if (identical(model, "robust")) {
    return(
      list(
        decision_return = target,
        decision_variance = variance,
        decision_volatility = sqrt(variance),
        nominal_return = target + 0.005,
        nominal_variance = variance * 0.9,
        nominal_volatility = sqrt(variance * 0.9)
      )
    )
  }

  list(
    decision_return = target,
    decision_variance = variance,
    decision_volatility = sqrt(variance),
    nominal_return = NA_real_,
    nominal_variance = NA_real_,
    nominal_volatility = NA_real_
  )
}


make_public_frontier_model_result <- function(
    model,
    assets,
    n_points,
    solver,
    failed_second_point = FALSE
) {
  endpoints <- switch(
    model,
    sample = c(0.01, 0.03),
    bayesian = c(0.015, 0.04),
    robust = c(0.005, 0.025)
  )

  first_weights <- stats::setNames(
    c(0.60, 0.40),
    assets
  )

  second_weights <- stats::setNames(
    c(0.30, 0.70),
    assets
  )

  first_point <- list(
    model = model,
    task = "frontier_point",
    target = endpoints[[1L]],
    weights = first_weights,
    evaluation = make_public_frontier_evaluation(
      model = model,
      target = endpoints[[1L]]
    ),
    status = "optimal",
    raw_status = "mock_optimal",
    solver = solver
  )

  if (failed_second_point) {
    second_point <- list(
      model = model,
      task = "frontier_point",
      target = endpoints[[2L]],
      weights = stats::setNames(
        rep(NA_real_, length(assets)),
        assets
      ),
      evaluation = rba_frontier_missing_evaluation(),
      status = "numerical_failure",
      raw_status = "mock_numerical_failure",
      solver = solver
    )
  } else {
    second_point <- list(
      model = model,
      task = "frontier_point",
      target = endpoints[[2L]],
      weights = second_weights,
      evaluation = make_public_frontier_evaluation(
        model = model,
        target = endpoints[[2L]]
      ),
      status = "optimal",
      raw_status = "mock_optimal",
      solver = solver
    )
  }

  list(
    model = model,
    range = list(
      model = model,
      target_start = endpoints[[1L]],
      target_max = endpoints[[2L]],
      targets = endpoints,
      n_points_requested = n_points,
      n_points_effective = 2L,
      is_degenerate = FALSE
    ),
    points = list(
      first_point,
      second_point
    ),
    solver = solver,
    control = list()
  )
}

test_that("rba_frontier orchestrates all models using one compiled constraint set", {
  assets <- c(
    "asset_a",
    "asset_b"
  )

  fit <- make_public_frontier_fit(
    assets
  )

  constraints <- make_public_frontier_constraints(
    assets
  )

  robustness <- make_public_frontier_robustness()

  specifications <- make_public_frontier_specifications()

  compiled <- structure(
    list(
      marker = "single_compilation"
    ),
    class = "rba_compiled_constraints"
  )

  observed <- new.env(
    parent = emptyenv()
  )

  observed$compile_count <- 0L
  observed$calls <- list()

  testthat::local_mocked_bindings(
    rba_validate_frontier_robustness = function(
    fit,
    robustness
    ) {
      invisible(robustness)
    },
    rba_compile_constraints = function(constraints) {
      observed$compile_count <- observed$compile_count + 1L

      compiled
    },
    rba_frontier_specifications = function(
    fit,
    robustness
    ) {
      specifications
    },
    rba_frontier_model = function(
    specification,
    compiled,
    n_points,
    solver,
    control = list(),
    robustness = NULL
    ) {
      model <- specification$model

      observed$calls[[model]] <- list(
        compiled = compiled,
        n_points = n_points,
        solver = solver,
        control = control,
        robustness = robustness
      )

      make_public_frontier_model_result(
        model = model,
        assets = assets,
        n_points = n_points,
        solver = solver,
        failed_second_point = identical(
          model,
          "robust"
        )
      )
    },
    .package = "rba"
  )

  control <- list(
    robust = list(
      marker = "robust_control"
    ),
    mean_variance = list(
      marker = "mean_variance_control"
    )
  )

  result <- rba_frontier(
    fit = fit,
    constraints = constraints,
    robustness = robustness,
    n_points = 2L,
    solvers = c(
      robust = "ecos",
      mean_variance = "osqp"
    ),
    control = control
  )

  expect_identical(
    observed$compile_count,
    1L
  )

  expect_identical(
    names(observed$calls),
    c(
      "sample",
      "bayesian",
      "robust"
    )
  )

  expect_true(
    all(
      vapply(
        observed$calls,
        function(call) {
          identical(
            call$compiled,
            compiled
          )
        },
        logical(1)
      )
    )
  )

  expect_identical(
    observed$calls$sample$solver,
    "osqp"
  )

  expect_identical(
    observed$calls$bayesian$solver,
    "osqp"
  )

  expect_identical(
    observed$calls$robust$solver,
    "ecos"
  )

  expect_identical(
    observed$calls$sample$control,
    list(
      marker = "mean_variance_control"
    )
  )

  expect_identical(
    observed$calls$bayesian$control,
    list(
      marker = "mean_variance_control"
    )
  )

  expect_identical(
    observed$calls$robust$control,
    list(
      marker = "robust_control"
    )
  )

  expect_null(
    observed$calls$sample$robustness
  )

  expect_null(
    observed$calls$bayesian$robustness
  )

  expect_identical(
    observed$calls$robust$robustness,
    robustness
  )
})

test_that("rba_frontier returns the compact public object", {
  assets <- c(
    "asset_a",
    "asset_b"
  )

  fit <- make_public_frontier_fit(
    assets
  )

  constraints <- make_public_frontier_constraints(
    assets
  )

  robustness <- make_public_frontier_robustness()

  specifications <- make_public_frontier_specifications()

  testthat::local_mocked_bindings(
    rba_validate_frontier_robustness = function(...) {
      invisible(NULL)
    },
    rba_compile_constraints = function(...) {
      structure(
        list(),
        class = "rba_compiled_constraints"
      )
    },
    rba_frontier_specifications = function(...) {
      specifications
    },
    rba_frontier_model = function(
    specification,
    compiled,
    n_points,
    solver,
    control = list(),
    robustness = NULL
    ) {
      make_public_frontier_model_result(
        model = specification$model,
        assets = assets,
        n_points = n_points,
        solver = solver
      )
    },
    .package = "rba"
  )

  result <- rba_frontier(
    fit = fit,
    constraints = constraints,
    robustness = robustness,
    n_points = 2L,
    solvers = c(
      mean_variance = "osqp",
      robust = "ecos"
    )
  )

  expect_s3_class(
    result,
    "rba_frontier"
  )

  expect_named(
    result,
    c(
      "points",
      "weights",
      "assets",
      "constraints",
      "solvers",
      "control",
      "metadata",
      "call"
    )
  )

  expect_identical(
    result$assets,
    assets
  )

  expect_identical(
    result$constraints,
    constraints
  )

  expect_identical(
    result$solvers,
    c(
      mean_variance = "osqp",
      robust = "ecos"
    )
  )

  expect_identical(
    result$control,
    list(
      mean_variance = list(),
      robust = list()
    )
  )

  expect_named(
    result$points,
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

  expect_named(
    result$weights,
    c(
      "model",
      "point",
      "asset",
      "weight"
    )
  )
})

test_that("rba_frontier preserves canonical model and asset order", {
  assets <- c(
    "asset_b",
    "asset_a"
  )

  fit <- make_public_frontier_fit(
    assets
  )

  constraints <- make_public_frontier_constraints(
    assets
  )

  robustness <- make_public_frontier_robustness()

  specifications <- make_public_frontier_specifications()

  testthat::local_mocked_bindings(
    rba_validate_frontier_robustness = function(...) {
      invisible(NULL)
    },
    rba_compile_constraints = function(...) {
      structure(
        list(),
        class = "rba_compiled_constraints"
      )
    },
    rba_frontier_specifications = function(...) {
      specifications
    },
    rba_frontier_model = function(
    specification,
    compiled,
    n_points,
    solver,
    control = list(),
    robustness = NULL
    ) {
      make_public_frontier_model_result(
        model = specification$model,
        assets = assets,
        n_points = n_points,
        solver = solver
      )
    },
    .package = "rba"
  )

  result <- rba_frontier(
    fit = fit,
    constraints = constraints,
    robustness = robustness,
    n_points = 2L,
    solvers = c(
      mean_variance = "osqp",
      robust = "ecos"
    )
  )

  expect_identical(
    result$points$model,
    rep(
      c(
        "sample",
        "bayesian",
        "robust"
      ),
      each = 2L
    )
  )

  expect_identical(
    result$points$point,
    rep(
      1:2,
      times = 3L
    )
  )

  expect_identical(
    result$weights$model,
    rep(
      c(
        "sample",
        "bayesian",
        "robust"
      ),
      each = 4L
    )
  )

  expect_identical(
    result$weights$asset,
    rep(
      c(
        "asset_b",
        "asset_a"
      ),
      times = 6L
    )
  )
})

test_that("rba_frontier preserves non-optimal individual points", {
  assets <- c(
    "asset_a",
    "asset_b"
  )

  fit <- make_public_frontier_fit(
    assets
  )

  constraints <- make_public_frontier_constraints(
    assets
  )

  robustness <- make_public_frontier_robustness()

  specifications <- make_public_frontier_specifications()

  testthat::local_mocked_bindings(
    rba_validate_frontier_robustness = function(...) {
      invisible(NULL)
    },
    rba_compile_constraints = function(...) {
      structure(
        list(),
        class = "rba_compiled_constraints"
      )
    },
    rba_frontier_specifications = function(...) {
      specifications
    },
    rba_frontier_model = function(
    specification,
    compiled,
    n_points,
    solver,
    control = list(),
    robustness = NULL
    ) {
      make_public_frontier_model_result(
        model = specification$model,
        assets = assets,
        n_points = n_points,
        solver = solver,
        failed_second_point = identical(
          specification$model,
          "robust"
        )
      )
    },
    .package = "rba"
  )

  result <- rba_frontier(
    fit = fit,
    constraints = constraints,
    robustness = robustness,
    n_points = 2L,
    solvers = c(
      mean_variance = "osqp",
      robust = "ecos"
    )
  )

  failed_point <- result$points[
    result$points$model == "robust" &
      result$points$point == 2L,
  ]

  failed_weights <- result$weights[
    result$weights$model == "robust" &
      result$weights$point == 2L,
  ]

  expect_equal(
    nrow(failed_point),
    1L
  )

  expect_identical(
    failed_point$status,
    "numerical_failure"
  )

  expect_identical(
    failed_point$target,
    0.025
  )

  expect_true(
    all(
      is.na(
        unlist(
          failed_point[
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

  expect_true(
    all(is.na(failed_weights$weight))
  )

  expect_identical(
    failed_weights$asset,
    assets
  )
})

test_that("rba_frontier rejects constraints with different asset order", {
  fit <- make_public_frontier_fit(
    c(
      "asset_a",
      "asset_b"
    )
  )

  constraints <- make_public_frontier_constraints(
    c(
      "asset_b",
      "asset_a"
    )
  )

  robustness <- make_public_frontier_robustness()

  observed <- new.env(
    parent = emptyenv()
  )

  observed$compile_called <- FALSE

  testthat::local_mocked_bindings(
    rba_validate_frontier_robustness = function(...) {
      invisible(NULL)
    },
    rba_compile_constraints = function(...) {
      observed$compile_called <- TRUE

      stop(
        "constraints must not be compiled"
      )
    },
    .package = "rba"
  )

  expect_error(
    rba_frontier(
      fit = fit,
      constraints = constraints,
      robustness = robustness,
      n_points = 2L,
      solvers = c(
        mean_variance = "osqp",
        robust = "ecos"
      )
    ),
    "exactly and in the same order"
  )

  expect_false(
    observed$compile_called
  )
})

test_that("rba_frontier records model-specific economic ranges", {
  assets <- c(
    "asset_a",
    "asset_b"
  )

  fit <- make_public_frontier_fit(
    assets
  )

  constraints <- make_public_frontier_constraints(
    assets
  )

  robustness <- make_public_frontier_robustness()

  specifications <- make_public_frontier_specifications()

  testthat::local_mocked_bindings(
    rba_validate_frontier_robustness = function(...) {
      invisible(NULL)
    },
    rba_compile_constraints = function(...) {
      structure(
        list(),
        class = "rba_compiled_constraints"
      )
    },
    rba_frontier_specifications = function(...) {
      specifications
    },
    rba_frontier_model = function(
    specification,
    compiled,
    n_points,
    solver,
    control = list(),
    robustness = NULL
    ) {
      make_public_frontier_model_result(
        model = specification$model,
        assets = assets,
        n_points = n_points,
        solver = solver
      )
    },
    .package = "rba"
  )

  result <- rba_frontier(
    fit = fit,
    constraints = constraints,
    robustness = robustness,
    n_points = 2L,
    solvers = c(
      mean_variance = "osqp",
      robust = "ecos"
    )
  )

  ranges <- result$metadata$ranges

  expect_named(
    ranges,
    c(
      "model",
      "target_start",
      "target_max",
      "n_points_requested",
      "n_points_effective",
      "is_degenerate"
    )
  )

  expect_identical(
    ranges$model,
    c(
      "sample",
      "bayesian",
      "robust"
    )
  )

  expect_equal(
    ranges$target_start,
    c(
      0.01,
      0.015,
      0.005
    )
  )

  expect_equal(
    ranges$target_max,
    c(
      0.03,
      0.04,
      0.025
    )
  )

  expect_identical(
    ranges$n_points_requested,
    rep(
      2L,
      3L
    )
  )
})

test_that("rba_frontier rejects constraints with a different asset count", {
  fit <- make_public_frontier_fit(
    c(
      "asset_a",
      "asset_b"
    )
  )

  constraints <- make_public_frontier_constraints(
    c(
      "asset_a",
      "asset_b",
      "asset_c"
    )
  )

  robustness <- make_public_frontier_robustness()

  observed <- new.env(
    parent = emptyenv()
  )

  observed$compile_called <- FALSE

  testthat::local_mocked_bindings(
    rba_validate_frontier_robustness = function(...) {
      invisible(NULL)
    },
    rba_compile_constraints = function(...) {
      observed$compile_called <- TRUE

      stop(
        "constraints must not be compiled"
      )
    },
    .package = "rba"
  )

  expect_error(
    rba_frontier(
      fit = fit,
      constraints = constraints,
      robustness = robustness,
      n_points = 2L,
      solvers = c(
        mean_variance = "osqp",
        robust = "ecos"
      )
    ),
    "asset universes"
  )

  expect_false(
    observed$compile_called
  )
})

test_that("frontier constraints allow matching unnamed asset universes", {
  fit <- make_public_frontier_fit(
    c(
      "asset_a",
      "asset_b"
    )
  )

  names(fit$posterior$mean) <- NULL

  constraints <- structure(
    list(
      asset_names = NULL,
      metadata = list(
        n_assets = 2L
      )
    ),
    class = "rba_constraints"
  )

  expect_invisible(
    rba_validate_frontier_constraints(
      fit = fit,
      constraints = constraints
    )
  )
})
