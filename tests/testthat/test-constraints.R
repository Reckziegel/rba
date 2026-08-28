make_constraint_returns <- function(
    named = TRUE
) {
  returns <- matrix(
    c(
      0.01,  0.02, -0.01,
      0.03,  0.01,  0.00,
      -0.01,  0.04,  0.02,
      0.02, -0.01,  0.03
    ),
    nrow = 4,
    byrow = TRUE
  )

  if (named) {
    colnames(returns) <- c(
      "asset_a",
      "asset_b",
      "asset_c"
    )
  }

  returns
}


test_that("constraint assets can be resolved from a matrix", {
  returns <- make_constraint_returns()

  assets <- resolve_constraint_assets(
    returns
  )

  expect_identical(
    assets$n_assets,
    3L
  )

  expect_identical(
    assets$asset_names,
    c(
      "asset_a",
      "asset_b",
      "asset_c"
    )
  )
})


test_that("constraint assets can be resolved from a data frame", {
  returns <- make_constraint_returns() |>
    as.data.frame()

  assets <- resolve_constraint_assets(
    returns
  )

  expect_identical(
    assets$n_assets,
    3L
  )

  expect_identical(
    assets$asset_names,
    names(returns)
  )
})


test_that("constraint assets preserve unnamed datasets", {
  returns <- make_constraint_returns(
    named = FALSE
  )

  assets <- resolve_constraint_assets(
    returns
  )

  expect_identical(
    assets$n_assets,
    3L
  )

  expect_null(
    assets$asset_names
  )
})


test_that("constraint assets can be supplied as names", {
  assets <- resolve_constraint_assets(
    c(
      "asset_a",
      "asset_b",
      "asset_c"
    )
  )

  expect_identical(
    assets$n_assets,
    3L
  )

  expect_identical(
    assets$asset_names,
    c(
      "asset_a",
      "asset_b",
      "asset_c"
    )
  )
})


test_that("constraint assets can be supplied as an asset count", {
  integer_assets <- resolve_constraint_assets(
    3L
  )

  numeric_assets <- resolve_constraint_assets(
    3
  )

  expect_identical(
    integer_assets,
    list(
      n_assets = 3L,
      asset_names = NULL
    )
  )

  expect_identical(
    numeric_assets,
    integer_assets
  )
})


test_that("constraint asset count must be a positive integer", {
  invalid_assets <- list(
    0,
    -1,
    2.5,
    Inf,
    NA_real_,
    c(2, 3)
  )

  for (assets in invalid_assets) {
    expect_error(
      resolve_constraint_assets(
        assets
      ),
      "must define a valid asset universe"
    )
  }
})


test_that("constraint asset names must be valid", {
  expect_error(
    resolve_constraint_assets(
      c(
        "asset_a",
        "",
        "asset_c"
      )
    ),
    "non-missing, non-empty, and unique"
  )

  expect_error(
    resolve_constraint_assets(
      c(
        "asset_a",
        NA_character_,
        "asset_c"
      )
    ),
    "non-missing, non-empty, and unique"
  )

  expect_error(
    resolve_constraint_assets(
      c(
        "asset_a",
        "asset_a"
      )
    ),
    "non-missing, non-empty, and unique"
  )
})


test_that("dataset asset errors refer to assets", {
  returns <- data.frame(
    asset_a = c(0.01, 0.02),
    asset_b = c("a", "b")
  )

  expect_error(
    resolve_constraint_assets(
      returns
    ),
    "columns of `assets` must be numeric"
  )
})


test_that("constraint resolution does not mutate the dataset", {
  returns <- make_constraint_returns()

  returns_before <- returns

  resolve_constraint_assets(
    returns
  )

  expect_identical(
    returns,
    returns_before
  )
})


test_that("constraint flags require scalar logical values", {
  invalid_flags <- list(
    NA,
    1,
    "TRUE",
    c(TRUE, FALSE)
  )

  for (flag in invalid_flags) {
    expect_error(
      validate_constraint_flag(
        flag,
        arg = "long_only"
      ),
      "`long_only` must be a single `TRUE` or `FALSE` value"
    )
  }

  expect_true(
    validate_constraint_flag(
      TRUE,
      arg = "long_only"
    )
  )

  expect_false(
    validate_constraint_flag(
      FALSE,
      arg = "long_only"
    )
  )
})


test_that("missing bounds become unbounded vectors", {
  bounds <- resolve_constraint_bounds(
    n_assets = 3L,
    asset_names = NULL,
    fully_invested = FALSE,
    long_only = FALSE
  )

  expect_identical(
    bounds$lower_bounds,
    rep(-Inf, 3)
  )

  expect_identical(
    bounds$upper_bounds,
    rep(Inf, 3)
  )
})


test_that("long-only portfolios default to zero lower bounds", {
  bounds <- resolve_constraint_bounds(
    n_assets = 3L,
    asset_names = NULL,
    fully_invested = TRUE,
    long_only = TRUE
  )

  expect_identical(
    bounds$lower_bounds,
    rep(0, 3)
  )

  expect_identical(
    bounds$upper_bounds,
    rep(Inf, 3)
  )
})


test_that("scalar bounds are expanded to every asset", {
  asset_names <- c(
    "asset_a",
    "asset_b",
    "asset_c"
  )

  bounds <- resolve_constraint_bounds(
    n_assets = 3L,
    asset_names = asset_names,
    fully_invested = TRUE,
    long_only = TRUE,
    lower_bounds = 0.05,
    upper_bounds = 0.60
  )

  expect_equal(
    unname(bounds$lower_bounds),
    rep(0.05, 3)
  )

  expect_equal(
    unname(bounds$upper_bounds),
    rep(0.60, 3)
  )

  expect_identical(
    names(bounds$lower_bounds),
    asset_names
  )

  expect_identical(
    names(bounds$upper_bounds),
    asset_names
  )
})


test_that("unnamed vector bounds inherit asset names", {
  asset_names <- c(
    "asset_a",
    "asset_b",
    "asset_c"
  )

  bounds <- resolve_constraint_bounds(
    n_assets = 3L,
    asset_names = asset_names,
    fully_invested = TRUE,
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

  expect_identical(
    names(bounds$lower_bounds),
    asset_names
  )

  expect_identical(
    names(bounds$upper_bounds),
    asset_names
  )
})


test_that("named bounds must match names and order exactly", {
  asset_names <- c(
    "asset_a",
    "asset_b",
    "asset_c"
  )

  expect_error(
    resolve_constraint_bounds(
      n_assets = 3L,
      asset_names = asset_names,
      fully_invested = TRUE,
      long_only = TRUE,
      upper_bounds = c(
        asset_b = 0.40,
        asset_a = 0.40,
        asset_c = 0.40
      )
    ),
    "must match the asset names exactly"
  )
})


test_that("named bounds are rejected for unnamed assets", {
  expect_error(
    resolve_constraint_bounds(
      n_assets = 3L,
      asset_names = NULL,
      fully_invested = TRUE,
      long_only = TRUE,
      upper_bounds = c(
        asset_a = 0.40,
        asset_b = 0.40,
        asset_c = 0.40
      )
    ),
    "cannot be matched to the asset universe"
  )
})


test_that("bound vectors must have compatible length", {
  expect_error(
    resolve_constraint_bounds(
      n_assets = 3L,
      asset_names = NULL,
      fully_invested = TRUE,
      long_only = FALSE,
      upper_bounds = c(
        0.20,
        0.30
      )
    ),
    "must have length 1 or 3"
  )
})


test_that("publicly supplied bounds must be finite", {
  expect_error(
    resolve_constraint_bounds(
      n_assets = 3L,
      asset_names = NULL,
      fully_invested = FALSE,
      long_only = FALSE,
      lower_bounds = c(
        -Inf,
        0,
        0
      )
    ),
    "only finite values"
  )

  expect_error(
    resolve_constraint_bounds(
      n_assets = 3L,
      asset_names = NULL,
      fully_invested = FALSE,
      long_only = FALSE,
      upper_bounds = c(
        Inf,
        1,
        1
      )
    ),
    "only finite values"
  )
})


test_that("long-only rejects negative explicit lower bounds", {
  expect_error(
    resolve_constraint_bounds(
      n_assets = 3L,
      asset_names = NULL,
      fully_invested = TRUE,
      long_only = TRUE,
      lower_bounds = c(
        0,
        -0.10,
        0
      )
    ),
    "inconsistent with `long_only`"
  )
})


test_that("lower bounds cannot exceed upper bounds", {
  expect_error(
    resolve_constraint_bounds(
      n_assets = 3L,
      asset_names = NULL,
      fully_invested = FALSE,
      long_only = FALSE,
      lower_bounds = c(
        0,
        0.50,
        0
      ),
      upper_bounds = c(
        1,
        0.40,
        1
      )
    ),
    "lower bound must be less than or equal"
  )
})


test_that("fully invested constraints reject excessive lower bounds", {
  expect_error(
    resolve_constraint_bounds(
      n_assets = 3L,
      asset_names = NULL,
      fully_invested = TRUE,
      long_only = TRUE,
      lower_bounds = c(
        0.40,
        0.40,
        0.30
      )
    ),
    "lower bounds require total exposure greater than 1"
  )
})


test_that("fully invested constraints reject insufficient upper bounds", {
  expect_error(
    resolve_constraint_bounds(
      n_assets = 3L,
      asset_names = NULL,
      fully_invested = TRUE,
      long_only = TRUE,
      upper_bounds = 0.30
    ),
    "upper bounds permit total exposure below 1"
  )
})


test_that("fully invested feasibility includes boundary cases", {
  expect_no_error(
    bounds <- resolve_constraint_bounds(
      n_assets = 2L,
      asset_names = NULL,
      fully_invested = TRUE,
      long_only = TRUE,
      lower_bounds = c(
        0.40,
        0.60
      ),
      upper_bounds = c(
        0.40,
        0.60
      )
    )
  )

  expect_equal(
    sum(bounds$lower_bounds),
    1
  )

  expect_equal(
    sum(bounds$upper_bounds),
    1
  )
})


test_that("non-fully-invested portfolios do not require exposure one", {
  expect_no_error(
    resolve_constraint_bounds(
      n_assets = 3L,
      asset_names = NULL,
      fully_invested = FALSE,
      long_only = TRUE,
      upper_bounds = 0.20
    )
  )
})

test_that("reference weights require a numeric vector", {
  expect_error(
    normalize_reference_weights(
      reference_weights = c(
        "0.40",
        "0.60"
      ),
      n_assets = 2L,
      asset_names = NULL
    ),
    "`reference_weights` must be a numeric vector"
  )

  expect_error(
    normalize_reference_weights(
      reference_weights = matrix(
        c(0.40, 0.60),
        ncol = 1
      ),
      n_assets = 2L,
      asset_names = NULL
    ),
    "`reference_weights` must be a numeric vector"
  )
})


test_that("reference weights must have the correct length", {
  expect_error(
    normalize_reference_weights(
      reference_weights = c(
        0.20,
        0.30,
        0.50
      ),
      n_assets = 2L,
      asset_names = NULL
    ),
    "must have length 2"
  )
})


test_that("reference weights must be finite", {
  expect_error(
    normalize_reference_weights(
      reference_weights = c(
        0.50,
        NA_real_
      ),
      n_assets = 2L,
      asset_names = NULL
    ),
    "only finite values"
  )

  expect_error(
    normalize_reference_weights(
      reference_weights = c(
        0.50,
        Inf
      ),
      n_assets = 2L,
      asset_names = NULL
    ),
    "only finite values"
  )
})


test_that("unnamed reference weights inherit asset names", {
  asset_names <- c(
    "asset_a",
    "asset_b"
  )

  result <- normalize_reference_weights(
    reference_weights = c(
      0.40,
      0.60
    ),
    n_assets = 2L,
    asset_names = asset_names
  )

  expect_identical(
    names(result),
    asset_names
  )

  expect_equal(
    unname(result),
    c(
      0.40,
      0.60
    )
  )
})


test_that("named reference weights preserve exact asset order", {
  asset_names <- c(
    "asset_a",
    "asset_b"
  )

  reference_weights <- c(
    asset_a = 0.40,
    asset_b = 0.60
  )

  result <- normalize_reference_weights(
    reference_weights = reference_weights,
    n_assets = 2L,
    asset_names = asset_names
  )

  expect_identical(
    result,
    reference_weights
  )
})


test_that("reference weights are never silently reordered", {
  asset_names <- c(
    "asset_a",
    "asset_b"
  )

  expect_error(
    normalize_reference_weights(
      reference_weights = c(
        asset_b = 0.60,
        asset_a = 0.40
      ),
      n_assets = 2L,
      asset_names = asset_names
    ),
    "must match the asset names exactly"
  )
})


test_that("named reference weights require named assets", {
  expect_error(
    normalize_reference_weights(
      reference_weights = c(
        asset_a = 0.40,
        asset_b = 0.60
      ),
      n_assets = 2L,
      asset_names = NULL
    ),
    "cannot be matched to the asset universe"
  )
})


test_that("turnover limit must be a finite non-negative scalar", {
  invalid_limits <- list(
    -0.10,
    Inf,
    NA_real_,
    c(0.10, 0.20),
    "0.10"
  )

  for (turnover_limit in invalid_limits) {
    expect_error(
      validate_turnover_limit(
        turnover_limit
      ),
      "single finite non-negative number"
    )
  }

  expect_identical(
    validate_turnover_limit(0),
    0
  )

  expect_identical(
    validate_turnover_limit(0.10),
    0.10
  )
})


test_that("minimum turnover is zero when reference is inside the box", {
  minimum_required <- compute_minimum_required_turnover(
    reference_weights = c(
      0.30,
      0.30,
      0.40
    ),
    lower_bounds = c(
      0,
      0,
      0
    ),
    upper_bounds = c(
      0.60,
      0.60,
      0.60
    ),
    fully_invested = TRUE
  )

  expect_equal(
    minimum_required,
    0
  )
})


test_that("minimum turnover captures mandatory buys without budget", {
  minimum_required <- compute_minimum_required_turnover(
    reference_weights = c(
      0.10,
      0.30,
      0.20
    ),
    lower_bounds = c(
      0.20,
      0.20,
      0.30
    ),
    upper_bounds = c(
      1,
      1,
      1
    ),
    fully_invested = FALSE
  )

  expect_equal(
    minimum_required,
    0.10
  )
})


test_that("minimum turnover captures mandatory sells without budget", {
  minimum_required <- compute_minimum_required_turnover(
    reference_weights = c(
      0.70,
      0.20,
      0.10
    ),
    lower_bounds = c(
      0,
      0,
      0
    ),
    upper_bounds = c(
      0.50,
      0.50,
      0.50
    ),
    fully_invested = FALSE
  )

  expect_equal(
    minimum_required,
    0.10
  )
})


test_that("minimum turnover combines buys and sells without budget", {
  minimum_required <- compute_minimum_required_turnover(
    reference_weights = c(
      0.70,
      0.10,
      0.20
    ),
    lower_bounds = c(
      0,
      0.30,
      0
    ),
    upper_bounds = c(
      0.50,
      1,
      1
    ),
    fully_invested = FALSE
  )

  expect_equal(
    minimum_required,
    0.20
  )
})


test_that("fully invested turnover balances mandatory buys and sells", {
  minimum_required <- compute_minimum_required_turnover(
    reference_weights = c(
      0.70,
      0.20,
      0.10
    ),
    lower_bounds = c(
      0,
      0.30,
      0
    ),
    upper_bounds = c(
      0.50,
      1,
      1
    ),
    fully_invested = TRUE
  )

  expect_equal(
    minimum_required,
    0.20
  )
})


test_that("fully invested turnover equals largest mandatory side", {
  minimum_required <- compute_minimum_required_turnover(
    reference_weights = c(
      0.60,
      0.25,
      0.15
    ),
    lower_bounds = c(
      0,
      0.40,
      0
    ),
    upper_bounds = c(
      0.50,
      1,
      1
    ),
    fully_invested = TRUE
  )

  expect_equal(
    minimum_required,
    0.15
  )
})


test_that("fully invested turnover accounts for reference net exposure", {
  minimum_required <- compute_minimum_required_turnover(
    reference_weights = c(
      0.30,
      0.30,
      0.20
    ),
    lower_bounds = c(
      0,
      0,
      0
    ),
    upper_bounds = c(
      1,
      1,
      1
    ),
    fully_invested = TRUE
  )

  expect_equal(
    minimum_required,
    0.10
  )
})


test_that("fully invested turnover handles excess reference exposure", {
  minimum_required <- compute_minimum_required_turnover(
    reference_weights = c(
      0.50,
      0.40,
      0.30
    ),
    lower_bounds = c(
      0,
      0,
      0
    ),
    upper_bounds = c(
      1,
      1,
      1
    ),
    fully_invested = TRUE
  )

  expect_equal(
    minimum_required,
    0.10
  )
})


test_that("turnover inputs must be supplied together", {
  expect_error(
    resolve_turnover_constraint(
      reference_weights = c(
        0.40,
        0.60
      ),
      turnover_limit = NULL,
      n_assets = 2L,
      asset_names = NULL,
      lower_bounds = c(
        0,
        0
      ),
      upper_bounds = c(
        1,
        1
      ),
      fully_invested = TRUE
    ),
    "must be supplied together"
  )

  expect_error(
    resolve_turnover_constraint(
      reference_weights = NULL,
      turnover_limit = 0.10,
      n_assets = 2L,
      asset_names = NULL,
      lower_bounds = c(
        0,
        0
      ),
      upper_bounds = c(
        1,
        1
      ),
      fully_invested = TRUE
    ),
    "must be supplied together"
  )
})


test_that("missing turnover inputs disable turnover", {
  result <- resolve_turnover_constraint(
    reference_weights = NULL,
    turnover_limit = NULL,
    n_assets = 2L,
    asset_names = NULL,
    lower_bounds = c(
      0,
      0
    ),
    upper_bounds = c(
      1,
      1
    ),
    fully_invested = TRUE
  )

  expect_identical(
    result,
    list(
      enabled = FALSE,
      reference_weights = NULL,
      limit = NULL,
      minimum_required = NULL
    )
  )
})


test_that("turnover constraint stores resolved information", {
  asset_names <- c(
    "asset_a",
    "asset_b",
    "asset_c"
  )

  result <- resolve_turnover_constraint(
    reference_weights = c(
      0.60,
      0.25,
      0.15
    ),
    turnover_limit = 0.20,
    n_assets = 3L,
    asset_names = asset_names,
    lower_bounds = c(
      asset_a = 0,
      asset_b = 0.40,
      asset_c = 0
    ),
    upper_bounds = c(
      asset_a = 0.50,
      asset_b = 1,
      asset_c = 1
    ),
    fully_invested = TRUE
  )

  expect_true(
    result$enabled
  )

  expect_identical(
    names(result$reference_weights),
    asset_names
  )

  expect_equal(
    result$limit,
    0.20
  )

  expect_equal(
    result$minimum_required,
    0.15
  )
})


test_that("reference portfolio need not satisfy final bounds", {
  expect_no_error(
    result <- resolve_turnover_constraint(
      reference_weights = c(
        0.70,
        0.20,
        0.10
      ),
      turnover_limit = 0.25,
      n_assets = 3L,
      asset_names = NULL,
      lower_bounds = c(
        0,
        0,
        0
      ),
      upper_bounds = c(
        0.50,
        0.50,
        0.50
      ),
      fully_invested = TRUE
    )
  )

  expect_equal(
    result$minimum_required,
    0.20
  )
})


test_that("turnover limit cannot be below minimum required", {
  expect_error(
    resolve_turnover_constraint(
      reference_weights = c(
        0.70,
        0.20,
        0.10
      ),
      turnover_limit = 0.15,
      n_assets = 3L,
      asset_names = NULL,
      lower_bounds = c(
        0,
        0,
        0
      ),
      upper_bounds = c(
        0.50,
        0.50,
        0.50
      ),
      fully_invested = TRUE
    ),
    "turnover constraint is infeasible"
  )
})


test_that("turnover feasibility includes the exact boundary", {
  expect_no_error(
    result <- resolve_turnover_constraint(
      reference_weights = c(
        0.75,
        0.25
      ),
      turnover_limit = 0.25,
      n_assets = 2L,
      asset_names = NULL,
      lower_bounds = c(
        0.50,
        0.50
      ),
      upper_bounds = c(
        0.50,
        0.50
      ),
      fully_invested = TRUE
    )
  )

  expect_equal(
    result$minimum_required,
    0.25
  )

  expect_equal(
    result$limit,
    result$minimum_required
  )
})


test_that("turnover resolution does not mutate reference weights", {
  asset_names <- c(
    "asset_a",
    "asset_b"
  )

  reference_weights <- c(
    asset_a = 0.40,
    asset_b = 0.60
  )

  reference_before <- reference_weights

  resolve_turnover_constraint(
    reference_weights = reference_weights,
    turnover_limit = 0.10,
    n_assets = 2L,
    asset_names = asset_names,
    lower_bounds = c(
      asset_a = 0,
      asset_b = 0
    ),
    upper_bounds = c(
      asset_a = 1,
      asset_b = 1
    ),
    fully_invested = TRUE
  )

  expect_identical(
    reference_weights,
    reference_before
  )
})

test_that("rba_constraints creates the expected object", {
  returns <- make_constraint_returns()

  constraints <- rba_constraints(
    assets = returns
  )

  expect_s3_class(
    constraints,
    "rba_constraints"
  )

  expect_named(
    constraints,
    c(
      "asset_names",
      "fully_invested",
      "long_only",
      "lower_bounds",
      "upper_bounds",
      "turnover",
      "metadata"
    )
  )

  expect_identical(
    constraints$asset_names,
    c(
      "asset_a",
      "asset_b",
      "asset_c"
    )
  )

  expect_true(
    constraints$fully_invested
  )

  expect_false(
    constraints$long_only
  )

  expect_identical(
    constraints$metadata$n_assets,
    3L
  )

  expect_identical(
    constraints$metadata$representation,
    "portfolio_constraints"
  )
})


test_that("rba_constraints uses datasets only to resolve asset universe", {
  returns <- make_constraint_returns()

  constraints <- rba_constraints(
    assets = returns
  )

  expect_false(
    any(
      vapply(
        constraints,
        identical,
        logical(1),
        returns
      )
    )
  )

  expect_false(
    "data" %in% names(constraints)
  )

  expect_false(
    "returns" %in% names(constraints)
  )
})


test_that("rba_constraints accepts a data frame asset universe", {
  returns <- make_constraint_returns() |>
    as.data.frame()

  constraints <- rba_constraints(
    assets = returns
  )

  expect_identical(
    constraints$asset_names,
    names(returns)
  )

  expect_identical(
    constraints$metadata$n_assets,
    3L
  )
})


test_that("rba_constraints accepts explicit asset names", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b",
      "asset_c"
    )
  )

  expect_identical(
    constraints$asset_names,
    c(
      "asset_a",
      "asset_b",
      "asset_c"
    )
  )

  expect_identical(
    constraints$metadata$n_assets,
    3L
  )
})


test_that("rba_constraints accepts an unnamed asset count", {
  constraints <- rba_constraints(
    assets = 3L
  )

  expect_null(
    constraints$asset_names
  )

  expect_identical(
    constraints$metadata$n_assets,
    3L
  )
})


test_that("default constraints are fully invested and allow shorts", {
  constraints <- rba_constraints(
    assets = 3L
  )

  expect_true(
    constraints$fully_invested
  )

  expect_false(
    constraints$long_only
  )

  expect_identical(
    constraints$lower_bounds,
    rep(-Inf, 3)
  )

  expect_identical(
    constraints$upper_bounds,
    rep(Inf, 3)
  )
})


test_that("long-only constraints expose effective zero lower bounds", {
  asset_names <- c(
    "asset_a",
    "asset_b",
    "asset_c"
  )

  constraints <- rba_constraints(
    assets = asset_names,
    long_only = TRUE
  )

  expect_true(
    constraints$long_only
  )

  expect_equal(
    unname(constraints$lower_bounds),
    rep(0, 3)
  )

  expect_identical(
    names(constraints$lower_bounds),
    asset_names
  )

  expect_identical(
    names(constraints$upper_bounds),
    asset_names
  )
})


test_that("rba_constraints stores normalized individual bounds", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b",
      "asset_c"
    ),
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

  expect_identical(
    constraints$lower_bounds,
    c(
      asset_a = 0.10,
      asset_b = 0.20,
      asset_c = 0.10
    )
  )

  expect_identical(
    constraints$upper_bounds,
    c(
      asset_a = 0.50,
      asset_b = 0.60,
      asset_c = 0.70
    )
  )
})


test_that("rba_constraints stores expanded scalar bounds", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b",
      "asset_c"
    ),
    long_only = TRUE,
    upper_bounds = 0.50
  )

  expect_equal(
    unname(constraints$upper_bounds),
    rep(0.50, 3)
  )

  expect_identical(
    names(constraints$upper_bounds),
    constraints$asset_names
  )
})


test_that("rba_constraints has disabled turnover by default", {
  constraints <- rba_constraints(
    assets = 3L
  )

  expect_false(
    constraints$turnover$enabled
  )

  expect_null(
    constraints$turnover$reference_weights
  )

  expect_null(
    constraints$turnover$limit
  )

  expect_null(
    constraints$turnover$minimum_required
  )

  expect_null(
    constraints$turnover$measure
  )
})


test_that("rba_constraints stores turnover constraint", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b",
      "asset_c"
    ),
    long_only = TRUE,
    upper_bounds = 0.50,
    reference_weights = c(
      asset_a = 0.60,
      asset_b = 0.25,
      asset_c = 0.15
    ),
    turnover_limit = 0.20
  )

  expect_true(
    constraints$turnover$enabled
  )

  expect_identical(
    constraints$turnover$reference_weights,
    c(
      asset_a = 0.60,
      asset_b = 0.25,
      asset_c = 0.15
    )
  )

  expect_identical(
    constraints$turnover$limit,
    0.20
  )

  expect_equal(
    constraints$turnover$minimum_required,
    0.10
  )

  expect_identical(
    constraints$turnover$measure,
    "half_l1"
  )
})


test_that("rba_constraints propagates names to reference weights", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b",
      "asset_c"
    ),
    reference_weights = c(
      0.40,
      0.35,
      0.25
    ),
    turnover_limit = 0.10
  )

  expect_identical(
    names(
      constraints$turnover$reference_weights
    ),
    constraints$asset_names
  )
})


test_that("rba_constraints rejects reordered bounds", {
  expect_error(
    rba_constraints(
      assets = c(
        "asset_a",
        "asset_b",
        "asset_c"
      ),
      upper_bounds = c(
        asset_b = 0.50,
        asset_a = 0.50,
        asset_c = 0.50
      )
    ),
    "must match the asset names exactly"
  )
})


test_that("rba_constraints rejects reordered reference weights", {
  expect_error(
    rba_constraints(
      assets = c(
        "asset_a",
        "asset_b",
        "asset_c"
      ),
      reference_weights = c(
        asset_b = 0.30,
        asset_a = 0.40,
        asset_c = 0.30
      ),
      turnover_limit = 0.10
    ),
    "must match the asset names exactly"
  )
})


test_that("rba_constraints detects box infeasibility before turnover", {
  expect_error(
    rba_constraints(
      assets = 3L,
      fully_invested = TRUE,
      long_only = TRUE,
      upper_bounds = 0.30
    ),
    "portfolio constraints are infeasible"
  )
})


test_that("rba_constraints detects turnover infeasibility", {
  expect_error(
    rba_constraints(
      assets = c(
        "asset_a",
        "asset_b",
        "asset_c"
      ),
      long_only = TRUE,
      upper_bounds = 0.50,
      reference_weights = c(
        asset_a = 0.70,
        asset_b = 0.20,
        asset_c = 0.10
      ),
      turnover_limit = 0.15
    ),
    "turnover constraint is infeasible"
  )
})


test_that("rba_constraints permits reference portfolios outside final bounds", {
  expect_no_error(
    constraints <- rba_constraints(
      assets = c(
        "asset_a",
        "asset_b",
        "asset_c"
      ),
      long_only = TRUE,
      upper_bounds = 0.50,
      reference_weights = c(
        asset_a = 0.70,
        asset_b = 0.20,
        asset_c = 0.10
      ),
      turnover_limit = 0.25
    )
  )

  expect_equal(
    constraints$turnover$minimum_required,
    0.20
  )
})


test_that("rba_constraints does not impose budget when disabled", {
  constraints <- rba_constraints(
    assets = 3L,
    fully_invested = FALSE,
    long_only = TRUE,
    upper_bounds = 0.20
  )

  expect_false(
    constraints$fully_invested
  )

  expect_equal(
    unname(constraints$upper_bounds),
    rep(0.20, 3)
  )
})


test_that("rba_constraints does not mutate dataset inputs", {
  returns <- make_constraint_returns()

  returns_before <- returns

  rba_constraints(
    assets = returns,
    long_only = TRUE,
    upper_bounds = 0.50
  )

  expect_identical(
    returns,
    returns_before
  )
})


test_that("rba_constraints does not mutate vector inputs", {
  asset_names <- c(
    "asset_a",
    "asset_b",
    "asset_c"
  )

  lower_bounds <- c(
    asset_a = 0,
    asset_b = 0,
    asset_c = 0
  )

  upper_bounds <- c(
    asset_a = 0.50,
    asset_b = 0.50,
    asset_c = 0.50
  )

  reference_weights <- c(
    asset_a = 0.40,
    asset_b = 0.35,
    asset_c = 0.25
  )

  asset_names_before <- asset_names
  lower_before <- lower_bounds
  upper_before <- upper_bounds
  reference_before <- reference_weights

  rba_constraints(
    assets = asset_names,
    lower_bounds = lower_bounds,
    upper_bounds = upper_bounds,
    reference_weights = reference_weights,
    turnover_limit = 0.10
  )

  expect_identical(
    asset_names,
    asset_names_before
  )

  expect_identical(
    lower_bounds,
    lower_before
  )

  expect_identical(
    upper_bounds,
    upper_before
  )

  expect_identical(
    reference_weights,
    reference_before
  )
})

test_that("summary.rba_constraints returns expected structure", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b",
      "asset_c"
    ),
    long_only = TRUE,
    lower_bounds = c(
      asset_a = 0,
      asset_b = 0.10,
      asset_c = 0
    ),
    upper_bounds = c(
      asset_a = 0.50,
      asset_b = 0.60,
      asset_c = 0.70
    )
  )

  result <- summary(
    constraints
  )

  expect_s3_class(
    result,
    "summary_rba_constraints"
  )

  expect_named(
    result,
    c(
      "portfolio",
      "bounds",
      "bound_structure",
      "turnover",
      "metadata"
    )
  )

  expect_named(
    result$portfolio,
    c(
      "n_assets",
      "fully_invested",
      "long_only"
    )
  )

  expect_named(
    result$bounds,
    c(
      "asset",
      "lower",
      "upper"
    )
  )

  expect_named(
    result$turnover,
    c(
      "enabled",
      "measure",
      "limit",
      "minimum_required",
      "feasibility_headroom",
      "reference_weights"
    )
  )
})


test_that("constraint summary reports bound structure correctly", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b",
      "asset_c"
    ),
    fully_invested = FALSE,
    lower_bounds = c(
      asset_a = -0.20,
      asset_b = -0.10,
      asset_c = 0
    ),
    upper_bounds = c(
      asset_a = 0.50,
      asset_b = 0.60,
      asset_c = 0
    )
  )

  result <- summary(
    constraints
  )

  expect_identical(
    result$bound_structure$n_assets,
    3L
  )

  expect_identical(
    result$bound_structure$n_lower_bounded,
    3L
  )

  expect_identical(
    result$bound_structure$n_upper_bounded,
    3L
  )

  expect_identical(
    result$bound_structure$n_fixed,
    1L
  )
})


test_that("constraint summary preserves exact effective bounds", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b",
      "asset_c"
    ),
    long_only = TRUE,
    upper_bounds = c(
      asset_a = 0.40,
      asset_b = 0.50,
      asset_c = 0.60
    )
  )

  result <- summary(
    constraints
  )

  expect_identical(
    result$bounds$asset,
    constraints$asset_names
  )

  expect_equal(
    result$bounds$lower,
    unname(constraints$lower_bounds)
  )

  expect_equal(
    result$bounds$upper,
    unname(constraints$upper_bounds)
  )
})


test_that("constraint summary creates display labels for unnamed assets", {
  constraints <- rba_constraints(
    assets = 3L,
    long_only = TRUE
  )

  result <- summary(
    constraints
  )

  expect_identical(
    result$bounds$asset,
    c(
      "asset_1",
      "asset_2",
      "asset_3"
    )
  )

  expect_null(
    constraints$asset_names
  )
})


test_that("constraint summary reports turnover headroom", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b",
      "asset_c"
    ),
    long_only = TRUE,
    upper_bounds = 0.50,
    reference_weights = c(
      asset_a = 0.70,
      asset_b = 0.20,
      asset_c = 0.10
    ),
    turnover_limit = 0.25
  )

  result <- summary(
    constraints
  )

  expect_true(
    result$turnover$enabled
  )

  expect_identical(
    result$turnover$measure,
    "half_l1"
  )

  expect_equal(
    result$turnover$limit,
    0.25
  )

  expect_equal(
    result$turnover$minimum_required,
    0.20
  )

  expect_equal(
    result$turnover$feasibility_headroom,
    0.05
  )
})


test_that("constraint summary has null turnover details when disabled", {
  constraints <- rba_constraints(
    assets = 3L
  )

  result <- summary(
    constraints
  )

  expect_false(
    result$turnover$enabled
  )

  expect_null(
    result$turnover$measure
  )

  expect_null(
    result$turnover$limit
  )

  expect_null(
    result$turnover$minimum_required
  )

  expect_null(
    result$turnover$feasibility_headroom
  )

  expect_null(
    result$turnover$reference_weights
  )
})


test_that("print.rba_constraints is compact and informative", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b",
      "asset_c"
    ),
    long_only = TRUE,
    upper_bounds = 0.50
  )

  returned <- NULL

  output <- cli::cli_fmt(
    {
      returned <- print(
        constraints
      )
    },
    collapse = TRUE,
    strip_newline = TRUE
  )

  expect_match(
    output,
    "rba_constraints"
  )

  expect_match(
    output,
    "Assets"
  )

  expect_match(
    output,
    "Fully invested"
  )

  expect_match(
    output,
    "Long only"
  )

  expect_match(
    output,
    "Bounds"
  )

  expect_match(
    output,
    "Turnover"
  )

  expect_identical(
    returned,
    constraints
  )
})


test_that("print.rba_constraints reports enabled turnover", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b",
      "asset_c"
    ),
    long_only = TRUE,
    upper_bounds = 0.50,
    reference_weights = c(
      asset_a = 0.70,
      asset_b = 0.20,
      asset_c = 0.10
    ),
    turnover_limit = 0.25
  )

  output <- cli::cli_fmt(
    {
      print(
        constraints
      )
    },
    collapse = TRUE,
    strip_newline = TRUE
  )

  expect_match(
    output,
    "Enabled.*yes"
  )

  expect_match(
    output,
    "Minimum required"
  )

  expect_match(
    output,
    "half L1 distance"
  )
})


test_that("print.rba_constraints reports disabled turnover", {
  constraints <- rba_constraints(
    assets = 3L
  )

  output <- cli::cli_fmt(
    {
      print(
        constraints
      )
    },
    collapse = TRUE,
    strip_newline = TRUE
  )

  expect_match(
    output,
    "Enabled.*no"
  )
})


test_that("print.summary_rba_constraints includes asset bounds", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b",
      "asset_c"
    ),
    long_only = TRUE,
    upper_bounds = 0.50
  )

  result <- summary(
    constraints
  )

  output <- cli::cli_fmt(
    {
      print(
        result
      )
    },
    collapse = TRUE,
    strip_newline = TRUE
  )

  expect_match(
    output,
    "Portfolio set"
  )

  expect_match(
    output,
    "Bound structure"
  )

  expect_match(
    output,
    "Asset bounds"
  )

  expect_match(
    output,
    "asset_a"
  )

  expect_match(
    output,
    "asset_b"
  )

  expect_match(
    output,
    "asset_c"
  )
})


test_that("print.summary_rba_constraints reports turnover feasibility", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b",
      "asset_c"
    ),
    long_only = TRUE,
    upper_bounds = 0.50,
    reference_weights = c(
      asset_a = 0.70,
      asset_b = 0.20,
      asset_c = 0.10
    ),
    turnover_limit = 0.25
  )

  output <- cli::cli_fmt(
    {
      print(
        summary(constraints)
      )
    },
    collapse = TRUE,
    strip_newline = TRUE
  )

  expect_match(
    output,
    "Minimum required"
  )

  expect_match(
    output,
    "Feasibility headroom"
  )

  expect_match(
    output,
    "half L1 distance"
  )
})


test_that("summary.rba_constraints does not mutate its input", {
  constraints <- rba_constraints(
    assets = c(
      "asset_a",
      "asset_b",
      "asset_c"
    ),
    long_only = TRUE,
    upper_bounds = 0.50
  )

  constraints_before <- constraints

  summary(
    constraints
  )

  expect_identical(
    constraints,
    constraints_before
  )
})
