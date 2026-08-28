new_rba_compiled_constraints <- function(
    lower,
    upper,
    a_eq,
    b_eq,
    a_ineq,
    b_ineq,
    variables,
    metadata
) {
  structure(
    list(
      lower = lower,
      upper = upper,
      a_eq = a_eq,
      b_eq = b_eq,
      a_ineq = a_ineq,
      b_ineq = b_ineq,
      variables = variables,
      metadata = metadata
    ),
    class = "rba_compiled_constraints"
  )
}


empty_constraint_matrix <- function(
    n_variables,
    variable_names = NULL
) {
  matrix(
    numeric(0),
    nrow = 0L,
    ncol = n_variables,
    dimnames = list(
      NULL,
      variable_names
    )
  )
}

compiled_constraint_variables <- function(
    n_assets,
    asset_names,
    has_turnover = FALSE
) {
  asset <- if (is.null(asset_names)) {
    rep(
      NA_character_,
      n_assets
    )
  } else {
    asset_names
  }

  weights <- data.frame(
    index = seq_len(n_assets),
    role = rep(
      "weight",
      n_assets
    ),
    asset = asset,
    stringsAsFactors = FALSE
  )

  if (!has_turnover) {
    return(weights)
  }

  auxiliaries <- data.frame(
    index = n_assets + seq_len(n_assets),
    role = rep(
      "turnover_auxiliary",
      n_assets
    ),
    asset = asset,
    stringsAsFactors = FALSE
  )

  rbind(
    weights,
    auxiliaries
  )
}


compiled_constraint_variable_names <- function(
    asset_names,
    has_turnover
) {
  if (is.null(asset_names)) {
    return(NULL)
  }

  if (!has_turnover) {
    return(asset_names)
  }

  c(
    paste0(
      "weight::",
      asset_names
    ),
    paste0(
      "turnover_auxiliary::",
      asset_names
    )
  )
}


compile_variable_bounds <- function(
    constraints,
    has_turnover,
    variable_names
) {
  if (!has_turnover) {
    return(
      list(
        lower = constraints$lower_bounds,
        upper = constraints$upper_bounds
      )
    )
  }

  n_assets <- constraints$metadata$n_assets

  lower <- c(
    unname(constraints$lower_bounds),
    rep(
      0,
      n_assets
    )
  )

  upper <- c(
    unname(constraints$upper_bounds),
    rep(
      Inf,
      n_assets
    )
  )

  if (!is.null(variable_names)) {
    names(lower) <- variable_names
    names(upper) <- variable_names
  }

  list(
    lower = lower,
    upper = upper
  )
}


compile_budget_constraint <- function(
    n_assets,
    n_variables,
    variable_names,
    fully_invested
) {
  if (!fully_invested) {
    return(
      list(
        a_eq = empty_constraint_matrix(
          n_variables = n_variables,
          variable_names = variable_names
        ),
        b_eq = numeric(0)
      )
    )
  }

  coefficients <- c(
    rep(
      1,
      n_assets
    ),
    rep(
      0,
      n_variables - n_assets
    )
  )

  a_eq <- matrix(
    coefficients,
    nrow = 1L,
    dimnames = list(
      "fully_invested",
      variable_names
    )
  )

  b_eq <- c(
    fully_invested = 1
  )

  list(
    a_eq = a_eq,
    b_eq = b_eq
  )
}


turnover_constraint_row_names <- function(
    n_assets,
    asset_names
) {
  labels <- if (is.null(asset_names)) {
    as.character(
      seq_len(n_assets)
    )
  } else {
    asset_names
  }

  c(
    paste0(
      "turnover_positive::",
      labels
    ),
    paste0(
      "turnover_negative::",
      labels
    ),
    "turnover_limit"
  )
}


compile_turnover_inequalities <- function(
    reference_weights,
    turnover_limit,
    variable_names,
    asset_names
) {
  n_assets <- length(
    reference_weights
  )

  identity <- diag(
    n_assets
  )

  positive_deviation <- cbind(
    identity,
    -identity
  )

  negative_deviation <- cbind(
    -identity,
    -identity
  )

  turnover_budget <- matrix(
    c(
      rep(0, n_assets),
      rep(1, n_assets)
    ),
    nrow = 1L
  )

  a_ineq <- rbind(
    positive_deviation,
    negative_deviation,
    turnover_budget
  )

  row_names <- turnover_constraint_row_names(
    n_assets = n_assets,
    asset_names = asset_names
  )

  dimnames(a_ineq) <- list(
    row_names,
    variable_names
  )

  b_ineq <- c(
    unname(reference_weights),
    -unname(reference_weights),
    2 * turnover_limit
  )

  names(b_ineq) <- row_names

  list(
    a_ineq = a_ineq,
    b_ineq = b_ineq
  )
}


rba_compile_constraints <- function(constraints) {
  if (!inherits(constraints, "rba_constraints")) {
    cli::cli_abort(
      "{.arg constraints} must be an {.cls rba_constraints} object."
    )
  }

  n_assets <- constraints$metadata$n_assets
  asset_names <- constraints$asset_names

  has_turnover <- isTRUE(
    constraints$turnover$enabled
  )

  n_variables <- if (has_turnover) {
    2L * n_assets
  } else {
    n_assets
  }

  variable_names <- compiled_constraint_variable_names(
    asset_names = asset_names,
    has_turnover = has_turnover
  )

  bounds <- compile_variable_bounds(
    constraints = constraints,
    has_turnover = has_turnover,
    variable_names = variable_names
  )

  budget <- compile_budget_constraint(
    n_assets = n_assets,
    n_variables = n_variables,
    variable_names = variable_names,
    fully_invested = constraints$fully_invested
  )

  if (has_turnover) {
    inequalities <- compile_turnover_inequalities(
      reference_weights = constraints$turnover$reference_weights,
      turnover_limit = constraints$turnover$limit,
      variable_names = variable_names,
      asset_names = asset_names
    )
  } else {
    inequalities <- list(
      a_ineq = empty_constraint_matrix(
        n_variables = n_variables,
        variable_names = variable_names
      ),
      b_ineq = numeric(0)
    )
  }

  variables <- compiled_constraint_variables(
    n_assets = n_assets,
    asset_names = asset_names,
    has_turnover = has_turnover
  )

  new_rba_compiled_constraints(
    lower = bounds$lower,
    upper = bounds$upper,
    a_eq = budget$a_eq,
    b_eq = budget$b_eq,
    a_ineq = inequalities$a_ineq,
    b_ineq = inequalities$b_ineq,
    variables = variables,
    metadata = list(
      n_assets = n_assets,
      n_variables = n_variables,
      n_equalities = nrow(
        budget$a_eq
      ),
      n_inequalities = nrow(
        inequalities$a_ineq
      ),
      has_turnover = has_turnover,
      representation = "linear_constraints"
    )
  )
}


