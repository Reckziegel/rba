rba_build_roi_base <- function(compiled) {

  if (!inherits(compiled, "rba_compiled_constraints")) {
    cli::cli_abort(
      "{.arg compiled} must inherit from
      {.cls rba_compiled_constraints}."
    )

  }

  variable_names <- rba_roi_variable_names(compiled)

  list(
    bounds = rba_build_roi_bounds(
      compiled = compiled,
      variable_names = variable_names
    ),
    constraints = rba_build_roi_linear_constraints(
      compiled = compiled,
      variable_names = variable_names
    ),
    variables = compiled$variables,
    metadata = compiled$metadata
  )

}


rba_roi_variable_names <- function(compiled) {

  name_sources <- list(
    names(compiled$lower),
    names(compiled$upper),
    colnames(compiled$a_eq),
    colnames(compiled$a_ineq)
  )

  name_sources <- Filter(f = Negate(is.null), x = name_sources)

  if (length(name_sources) == 0L) {
    return(NULL)
  }

  variable_names <- name_sources[[1L]]
  n_variables    <- compiled$metadata$n_variables

  if (length(variable_names) != n_variables) {
    cli::cli_abort(
      "Internal error: compiled variable names have an invalid length."
    )
  }

  names_match <- vapply(
    name_sources,
    FUN = function(x) identical(x, variable_names),
    FUN.VALUE = logical(1)
  )

  if (!all(names_match)) {
    cli::cli_abort(
      "Internal error: compiled variable names are inconsistent."
    )
  }

  variable_names

}


rba_build_roi_bounds <- function(compiled, variable_names) {

  n_variables <- compiled$metadata$n_variables

  ROI::V_bound(
    lb = unname(compiled$lower),
    ub = unname(compiled$upper),
    nobj = n_variables,
    ld = -Inf,
    ud = Inf,
    names = variable_names
  )
}


rba_build_roi_linear_constraints <- function(compiled, variable_names) {

  equality_constraints   <- NULL
  inequality_constraints <- NULL

  n_equalities   <- nrow(compiled$a_eq)
  n_inequalities <- nrow(compiled$a_ineq)

  if (n_equalities > 0L) {
    equality_constraints <- ROI::L_constraint(
      L     = compiled$a_eq,
      dir   = rep("==", n_equalities),
      rhs   = compiled$b_eq,
      names = variable_names
    )
  }

  if (n_inequalities > 0L) {
    inequality_constraints <- ROI::L_constraint(
      L     = compiled$a_ineq,
      dir   = rep("<=", n_inequalities),
      rhs   = compiled$b_ineq,
      names = variable_names
    )
  }

  if (is.null(equality_constraints)) {
    return(inequality_constraints)
  }

  if (is.null(inequality_constraints)) {
    return(equality_constraints)
  }

  rbind(equality_constraints, inequality_constraints, use.names = FALSE)

}

rba_build_roi_mean_variance_problem <- function(compiled, expected_returns, covariance, target = NULL) {

  roi_base <- rba_build_roi_base(compiled)

  rba_validate_roi_mean_variance_inputs(
    compiled         = compiled,
    expected_returns = expected_returns,
    covariance       = covariance,
    target           = target
  )

  objective <- rba_build_roi_variance_objective(compiled = compiled, covariance = covariance)

  target_constraint <- NULL

  if (!is.null(target)) {
    target_constraint <- rba_build_roi_return_constraint(
      compiled         = compiled,
      expected_returns = expected_returns,
      target           = target
    )
  }

  constraints <- rba_bind_roi_constraints(roi_base$constraints, target_constraint)

  op <- ROI::OP(
    objective   = objective,
    constraints = constraints,
    bounds      = roi_base$bounds,
    maximum     = FALSE
  )

  task <- if (is.null(target)) "minimum_risk" else "frontier_point"

  list(
    op = op,
    variables = roi_base$variables,
    metadata = c(
      roi_base$metadata,
      list(
        task = task,
        target = target,
        problem_type = "quadratic_program"
      )
    )
  )
}


rba_build_roi_variance_objective <- function(compiled, covariance) {

  n_variables    <- compiled$metadata$n_variables
  weight_indices <- rba_roi_weight_indices(compiled)
  variable_names <- rba_roi_variable_names(compiled)

  quadratic <- matrix(0, nrow = n_variables, ncol = n_variables)
  quadratic[weight_indices, weight_indices] <- 2 * unname(covariance)

  ROI::Q_objective(Q = quadratic, L = numeric(n_variables), names = variable_names)

}


rba_build_roi_return_constraint <- function(compiled, expected_returns, target) {

  n_variables    <- compiled$metadata$n_variables
  weight_indices <- rba_roi_weight_indices(compiled)
  variable_names <- rba_roi_variable_names(compiled)

  coefficients <- numeric(n_variables)
  coefficients[weight_indices] <- unname(expected_returns)

  ROI::L_constraint(
    L = matrix(
      coefficients,
      nrow = 1L
    ),
    dir = ">=",
    rhs = target,
    names = variable_names
  )
}


rba_bind_roi_constraints <- function(base_constraints, additional_constraints) {

  if (is.null(base_constraints)) {
    return(additional_constraints)
  }

  if (is.null(additional_constraints)) {
    return(base_constraints)
  }

  rbind(base_constraints, additional_constraints, use.names = FALSE)

}


rba_roi_weight_indices <- function(compiled) {

  weight_indices <- which(compiled$variables$role == "weight")

  if (length(weight_indices) != compiled$metadata$n_assets) {
    cli::cli_abort(
      "Internal error: compiled constraints have an invalid number of
      weight variables."
    )
  }

  weight_indices

}


rba_roi_asset_names <- function(compiled) {

  weight_indices <- rba_roi_weight_indices(compiled)
  asset_names <- compiled$variables$asset[weight_indices]

  if (all(is.na(asset_names))) {
    return(NULL)
  }

  if (anyNA(asset_names)) {
    cli::cli_abort(
      "Internal error: compiled asset identity is inconsistent."
    )
  }

  asset_names

}


rba_validate_roi_mean_variance_inputs <- function(compiled, expected_returns, covariance, target) {

  n_assets <- compiled$metadata$n_assets
  asset_names <- rba_roi_asset_names(compiled)

  if (
    !is.numeric(expected_returns) ||
    length(expected_returns) != n_assets ||
    any(!is.finite(expected_returns))
  ) {
    cli::cli_abort(
      "{.arg expected_returns} must be a finite numeric vector of length
      {n_assets}."
    )
  }

  rba_validate_roi_vector_names(
    x = expected_returns,
    asset_names = asset_names,
    arg = "expected_returns"
  )

  if (
    !is.matrix(covariance) ||
    !is.numeric(covariance) ||
    !identical(
      dim(covariance),
      c(n_assets, n_assets)
    ) ||
    any(!is.finite(covariance))
  ) {
    cli::cli_abort(
      "{.arg covariance} must be a finite numeric {n_assets} by
      {n_assets} matrix."
    )
  }

  covariance_values <- unname(covariance)

  if (!identical(covariance_values, t(covariance_values))) {
    cli::cli_abort(
      "{.arg covariance} must be symmetric."
    )
  }

  rba_validate_roi_matrix_names(
    x = covariance,
    asset_names = asset_names,
    arg = "covariance"
  )

  if (
    !is.null(target) &&
    (
      !is.numeric(target) ||
      length(target) != 1L ||
      !is.finite(target)
    )
  ) {
    cli::cli_abort(
      "{.arg target} must be NULL or a single finite numeric value."
    )
  }

  invisible(NULL)
}


rba_validate_roi_vector_names <- function(x, asset_names, arg) {

  x_names <- names(x)

  if (is.null(asset_names)) {
    if (!is.null(x_names)) {
      cli::cli_abort(
        "{.arg {arg}} cannot be named when the asset universe is unnamed."
      )
    }

    return(invisible(NULL))
  }

  if (
    !is.null(x_names) &&
    !identical(x_names, asset_names)
  ) {
    cli::cli_abort(
      "Names and order of {.arg {arg}} must exactly match the asset
      universe."
    )
  }

  invisible(NULL)
}


rba_validate_roi_matrix_names <- function(x, asset_names, arg) {

  row_names <- rownames(x)
  column_names <- colnames(x)

  has_names <- !is.null(row_names) || !is.null(column_names)

  if (is.null(asset_names)) {
    if (has_names) {
      cli::cli_abort(
        "{.arg {arg}} cannot have dimension names when the asset universe
        is unnamed."
      )
    }

    return(invisible(NULL))
  }

  if (!has_names) {
    return(invisible(NULL))
  }

  names_match <- !is.null(row_names) &&
    !is.null(column_names) &&
    identical(row_names, asset_names) &&
    identical(column_names, asset_names)

  if (!names_match) {
    cli::cli_abort(
      "Row and column names of {.arg {arg}} must exactly match the asset
      universe and its order."
    )
  }

  invisible(NULL)
}

rba_build_roi_robust_problem <- function(
    compiled,
    mean_center,
    mean_dispersion,
    mean_radius,
    target = NULL
) {
  rba_validate_roi_robust_inputs(
    compiled = compiled,
    mean_center = mean_center,
    mean_dispersion = mean_dispersion,
    mean_radius = mean_radius,
    target = target
  )

  chol_dispersion <- rba_chol_roi_mean_dispersion(mean_dispersion)
  roi_base <- rba_build_roi_robust_base(compiled)
  objective <- rba_build_roi_risk_objective(compiled)

  target_constraint <- NULL

  if (!is.null(target)) {
    target_constraint <- rba_build_roi_robust_return_constraint(
      compiled = compiled,
      mean_center = mean_center,
      mean_radius = mean_radius,
      target = target
    )
  }

  linear_constraints <- rba_bind_roi_constraints(
    roi_base$constraints,
    target_constraint
  )

  risk_constraint <- rba_build_roi_risk_cone(
    compiled = compiled,
    chol_dispersion = chol_dispersion
  )

  constraints <- rba_bind_roi_constraints(
    linear_constraints,
    risk_constraint
  )

  op <- ROI::OP(
    objective = objective,
    constraints = constraints,
    bounds = roi_base$bounds,
    maximum = FALSE
  )

  task <- if (is.null(target)) {
    "minimum_risk"
  } else {
    "frontier_point"
  }

  list(
    op = op,
    variables = roi_base$variables,
    metadata = c(
      roi_base$metadata,
      list(
        task = task,
        target = target,
        problem_type = "second_order_cone_program"
      )
    )
  )
}


rba_build_roi_robust_base <- function(compiled) {
  if (!inherits(compiled, "rba_compiled_constraints")) {
    cli::cli_abort(
      "{.arg compiled} must inherit from
      {.cls rba_compiled_constraints}."
    )
  }

  n_compiled_variables <- compiled$metadata$n_variables
  n_variables <- n_compiled_variables + 1L
  variable_names <- rba_roi_robust_variable_names(compiled)

  bounds <- ROI::V_bound(
    lb = c(
      unname(compiled$lower),
      0
    ),
    ub = c(
      unname(compiled$upper),
      Inf
    ),
    nobj = n_variables,
    ld = -Inf,
    ud = Inf,
    names = variable_names
  )

  equality_constraints <- NULL
  inequality_constraints <- NULL

  if (nrow(compiled$a_eq) > 0L) {
    equality_constraints <- ROI::L_constraint(
      L = cbind(
        compiled$a_eq,
        risk_auxiliary = 0
      ),
      dir = rep(
        "==",
        nrow(compiled$a_eq)
      ),
      rhs = compiled$b_eq,
      names = variable_names
    )
  }

  if (nrow(compiled$a_ineq) > 0L) {
    inequality_constraints <- ROI::L_constraint(
      L = cbind(
        compiled$a_ineq,
        risk_auxiliary = 0
      ),
      dir = rep(
        "<=",
        nrow(compiled$a_ineq)
      ),
      rhs = compiled$b_ineq,
      names = variable_names
    )
  }

  constraints <- rba_bind_roi_constraints(
    equality_constraints,
    inequality_constraints
  )

  variables <- rba_add_roi_risk_variable(
    compiled$variables,
    index = n_variables
  )

  metadata <- compiled$metadata
  metadata$n_variables <- n_variables
  metadata$has_risk_auxiliary <- TRUE

  list(
    bounds = bounds,
    constraints = constraints,
    variables = variables,
    metadata = metadata
  )
}


rba_roi_robust_variable_names <- function(compiled) {
  variable_names <- rba_roi_variable_names(compiled)

  if (is.null(variable_names)) {
    return(NULL)
  }

  c(
    variable_names,
    "risk_auxiliary"
  )
}


rba_add_roi_risk_variable <- function(
    variables,
    index
) {
  risk_variable <- data.frame(
    index = as.integer(index),
    role = "risk_auxiliary",
    asset = NA_character_,
    stringsAsFactors = FALSE
  )

  variables <- rbind(
    variables,
    risk_variable
  )

  rownames(variables) <- NULL

  variables
}


rba_build_roi_risk_objective <- function(compiled) {
  n_variables <- compiled$metadata$n_variables + 1L
  risk_index <- n_variables
  variable_names <- rba_roi_robust_variable_names(compiled)

  coefficients <- numeric(n_variables)
  coefficients[risk_index] <- 1

  ROI::L_objective(
    L = coefficients,
    names = variable_names
  )
}


rba_build_roi_robust_return_constraint <- function(
    compiled,
    mean_center,
    mean_radius,
    target
) {
  n_variables <- compiled$metadata$n_variables + 1L
  weight_indices <- rba_roi_weight_indices(compiled)
  risk_index <- n_variables
  variable_names <- rba_roi_robust_variable_names(compiled)

  coefficients <- numeric(n_variables)

  coefficients[weight_indices] <- unname(
    mean_center
  )

  coefficients[risk_index] <- -mean_radius

  ROI::L_constraint(
    L = matrix(
      coefficients,
      nrow = 1L
    ),
    dir = ">=",
    rhs = target,
    names = variable_names
  )
}


rba_build_roi_risk_cone <- function(
    compiled,
    chol_dispersion
) {
  n_assets <- compiled$metadata$n_assets
  n_variables <- compiled$metadata$n_variables + 1L

  weight_indices <- rba_roi_weight_indices(compiled)
  risk_index <- n_variables

  variable_names <- rba_roi_robust_variable_names(compiled)

  cone_matrix <- matrix(
    0,
    nrow = n_assets + 1L,
    ncol = n_variables
  )

  cone_matrix[1L, risk_index] <- -1

  cone_matrix[
    seq.int(
      from = 2L,
      to = n_assets + 1L
    ),
    weight_indices
  ] <- -chol_dispersion

  ROI::C_constraint(
    L = cone_matrix,
    cones = ROI::K_soc(
      n_assets + 1L
    ),
    rhs = numeric(
      n_assets + 1L
    ),
    names = variable_names
  )
}


rba_chol_roi_mean_dispersion <- function(
    mean_dispersion
) {
  tryCatch(
    chol(
      unname(mean_dispersion)
    ),
    error = function(cnd) {
      cli::cli_abort(
        "{.arg mean_dispersion} must be positive definite.",
        parent = cnd
      )
    }
  )
}


rba_validate_roi_robust_inputs <- function(
    compiled,
    mean_center,
    mean_dispersion,
    mean_radius,
    target
) {
  if (!inherits(compiled, "rba_compiled_constraints")) {
    cli::cli_abort(
      "{.arg compiled} must inherit from
      {.cls rba_compiled_constraints}."
    )
  }

  n_assets <- compiled$metadata$n_assets
  asset_names <- rba_roi_asset_names(compiled)

  if (
    !is.numeric(mean_center) ||
    length(mean_center) != n_assets ||
    any(!is.finite(mean_center))
  ) {
    cli::cli_abort(
      "{.arg mean_center} must be a finite numeric vector of length
      {n_assets}."
    )
  }

  rba_validate_roi_vector_names(
    x = mean_center,
    asset_names = asset_names,
    arg = "mean_center"
  )

  if (
    !is.matrix(mean_dispersion) ||
    !is.numeric(mean_dispersion) ||
    !identical(
      dim(mean_dispersion),
      c(n_assets, n_assets)
    ) ||
    any(!is.finite(mean_dispersion))
  ) {
    cli::cli_abort(
      "{.arg mean_dispersion} must be a finite numeric {n_assets} by
      {n_assets} matrix."
    )
  }

  dispersion_values <- unname(
    mean_dispersion
  )

  if (
    !identical(
      dispersion_values,
      t(dispersion_values)
    )
  ) {
    cli::cli_abort(
      "{.arg mean_dispersion} must be symmetric."
    )
  }

  rba_validate_roi_matrix_names(
    x = mean_dispersion,
    asset_names = asset_names,
    arg = "mean_dispersion"
  )

  if (
    !is.numeric(mean_radius) ||
    length(mean_radius) != 1L ||
    !is.finite(mean_radius) ||
    mean_radius < 0
  ) {
    cli::cli_abort(
      "{.arg mean_radius} must be a single finite non-negative numeric
      value."
    )
  }

  if (
    !is.null(target) &&
    (
      !is.numeric(target) ||
      length(target) != 1L ||
      !is.finite(target)
    )
  ) {
    cli::cli_abort(
      "{.arg target} must be NULL or a single finite numeric value."
    )
  }

  invisible(NULL)
}

rba_build_roi_maximum_return_problem <- function(
    compiled,
    expected_returns
) {
  roi_base <- rba_build_roi_base(compiled)

  rba_validate_roi_expected_returns(
    compiled = compiled,
    expected_returns = expected_returns
  )

  objective <- rba_build_roi_return_objective(
    compiled = compiled,
    expected_returns = expected_returns
  )

  op <- ROI::OP(
    objective = objective,
    constraints = roi_base$constraints,
    bounds = roi_base$bounds,
    maximum = TRUE
  )

  list(
    op = op,
    variables = roi_base$variables,
    metadata = c(
      roi_base$metadata,
      list(
        task = "maximum_decision_return",
        target = NULL,
        problem_type = "linear_program"
      )
    )
  )
}


rba_build_roi_return_objective <- function(
    compiled,
    expected_returns
) {
  n_variables <- compiled$metadata$n_variables
  weight_indices <- rba_roi_weight_indices(compiled)
  variable_names <- rba_roi_variable_names(compiled)

  coefficients <- numeric(n_variables)

  coefficients[weight_indices] <- unname(
    expected_returns
  )

  ROI::L_objective(
    L = coefficients,
    names = variable_names
  )
}


rba_validate_roi_expected_returns <- function(
    compiled,
    expected_returns
) {
  if (!inherits(compiled, "rba_compiled_constraints")) {
    cli::cli_abort(
      "{.arg compiled} must inherit from
      {.cls rba_compiled_constraints}."
    )
  }

  n_assets <- compiled$metadata$n_assets
  asset_names <- rba_roi_asset_names(compiled)

  if (
    !is.numeric(expected_returns) ||
    length(expected_returns) != n_assets ||
    any(!is.finite(expected_returns))
  ) {
    cli::cli_abort(
      "{.arg expected_returns} must be a finite numeric vector of length
      {n_assets}."
    )
  }

  rba_validate_roi_vector_names(
    x = expected_returns,
    asset_names = asset_names,
    arg = "expected_returns"
  )

  invisible(NULL)
}


rba_build_roi_robust_maximum_return_problem <- function(
    compiled,
    mean_center,
    mean_dispersion,
    mean_radius
) {
  rba_validate_roi_robust_inputs(
    compiled = compiled,
    mean_center = mean_center,
    mean_dispersion = mean_dispersion,
    mean_radius = mean_radius,
    target = NULL
  )

  chol_dispersion <- rba_chol_roi_mean_dispersion(
    mean_dispersion
  )

  roi_base <- rba_build_roi_robust_base(
    compiled
  )

  objective <- rba_build_roi_robust_return_objective(
    compiled = compiled,
    mean_center = mean_center,
    mean_radius = mean_radius
  )

  risk_constraint <- rba_build_roi_risk_cone(
    compiled = compiled,
    chol_dispersion = chol_dispersion
  )

  constraints <- rba_bind_roi_constraints(
    roi_base$constraints,
    risk_constraint
  )

  op <- ROI::OP(
    objective = objective,
    constraints = constraints,
    bounds = roi_base$bounds,
    maximum = TRUE
  )

  list(
    op = op,
    variables = roi_base$variables,
    metadata = c(
      roi_base$metadata,
      list(
        task = "maximum_decision_return",
        target = NULL,
        problem_type = "second_order_cone_program"
      )
    )
  )
}


rba_build_roi_robust_return_objective <- function(
    compiled,
    mean_center,
    mean_radius
) {
  n_variables <- compiled$metadata$n_variables + 1L
  weight_indices <- rba_roi_weight_indices(compiled)
  risk_index <- n_variables
  variable_names <- rba_roi_robust_variable_names(compiled)

  coefficients <- numeric(n_variables)

  coefficients[weight_indices] <- unname(
    mean_center
  )

  coefficients[risk_index] <- -mean_radius

  ROI::L_objective(
    L = coefficients,
    names = variable_names
  )
}

rba_solve_roi_problem <- function(
    problem,
    solver,
    control = list()
) {
  rba_validate_roi_problem(
    problem
  )

  rba_validate_roi_solver(
    solver
  )

  if (!is.list(control)) {
    cli::cli_abort(
      "{.arg control} must be a list."
    )
  }

  solver_available <- rba_roi_require_solver(
    solver
  )

  if (!isTRUE(solver_available)) {
    cli::cli_abort(
      c(
        "Solver {.val {solver}} is not available through ROI.",
        "i" = "Install and register a compatible ROI solver plugin."
      ),
      class = "rba_solver_unavailable"
    )
  }

  applicable_solvers <- rba_roi_applicable_solvers(
    problem$op
  )

  if (!solver %in% applicable_solvers) {
    details <- if (length(applicable_solvers) > 0L) {
      paste(
        applicable_solvers,
        collapse = ", "
      )
    } else {
      "none"
    }

    cli::cli_abort(
      c(
        "Solver {.val {solver}} is not applicable to this optimization problem.",
        "i" = "Applicable registered solvers: {details}."
      ),
      class = "rba_solver_not_applicable"
    )
  }

  raw_solution <- rba_roi_solve(
    op = problem$op,
    solver = solver,
    control = control
  )

  rba_standardize_roi_solution(
    raw_solution = raw_solution,
    problem = problem,
    solver = solver
  )
}


rba_standardize_roi_solution <- function(
    raw_solution,
    problem,
    solver
) {
  raw_status <- rba_roi_solution(
    raw_solution,
    type = "status"
  )

  status_code <- rba_roi_solution(
    raw_solution,
    type = "status_code"
  )

  status <- rba_normalize_roi_status(
    raw_status = raw_status,
    status_code = status_code
  )

  if (identical(status, "optimal")) {
    primal <- rba_roi_solution(
      raw_solution,
      type = "primal"
    )

    objective_value <- rba_roi_solution(
      raw_solution,
      type = "objval"
    )

    rba_validate_roi_primal_solution(
      primal = primal,
      objective_value = objective_value,
      problem = problem,
      solver = solver
    )

    primal <- unname(
      primal
    )
  } else {
    primal <- NULL
    objective_value <- NA_real_
  }

  list(
    status = status,
    solution = primal,
    objective_value = objective_value,
    solver = solver,
    raw_status = raw_status,
    raw_message = rba_roi_solution(
      raw_solution,
      type = "msg"
    ),
    raw = raw_solution
  )
}


rba_normalize_roi_status <- function(
    raw_status,
    status_code
) {
  if (
    length(status_code) == 1L &&
    !is.na(status_code) &&
    status_code == 0L
  ) {
    return("optimal")
  }

  status_text <- rba_roi_status_text(
    raw_status
  )

  if (
    grepl(
      "INF_OR_UNBD|INFEASIBLE.*UNBOUNDED|UNBOUNDED.*INFEASIBLE",
      status_text
    )
  ) {
    return("infeasible_or_unbounded")
  }

  if (
    grepl(
      "UNBOUNDED|DINF|DUAL[_ ]?INFEAS",
      status_text
    )
  ) {
    return("unbounded")
  }

  if (
    grepl(
      "INFEASIBLE|PINF|PRIMAL[_ ]?INFEAS",
      status_text
    )
  ) {
    return("infeasible")
  }

  if (
    grepl(
      "MAXIT|MAX[_ ]?ITER|ITERATION.*LIMIT|ITERATION.*REACHED",
      status_text
    )
  ) {
    return("iteration_limit")
  }

  if (
    grepl(
      "NUMERIC|OUTCONE|FATAL|FAILED|FAILURE",
      status_text
    )
  ) {
    return("numerical_failure")
  }

  "unknown"
}


rba_roi_status_text <- function(
    raw_status
) {
  symbol <- rba_roi_status_value(
    raw_status,
    "symbol"
  )

  message <- rba_roi_status_value(
    raw_status,
    "message"
  )

  toupper(
    paste(
      symbol,
      message,
      collapse = " "
    )
  )
}


rba_roi_status_value <- function(
    raw_status,
    field
) {
  if (
    !is.list(raw_status) ||
    !is.list(raw_status$msg) ||
    is.null(raw_status$msg[[field]])
  ) {
    return("")
  }

  value <- raw_status$msg[[field]]

  if (length(value) == 0L) {
    return("")
  }

  paste(
    value,
    collapse = " "
  )
}


rba_extract_roi_weights <- function(
    result,
    problem
) {
  if (!identical(result$status, "optimal")) {
    cli::cli_abort(
      "Portfolio weights cannot be extracted from a non-optimal solution.",
      class = "rba_solver_nonoptimal"
    )
  }

  if (
    !is.numeric(result$solution) ||
    length(result$solution) != nrow(problem$variables)
  ) {
    cli::cli_abort(
      "Internal error: solver solution has an invalid dimension."
    )
  }

  weight_indices <- which(
    problem$variables$role == "weight"
  )

  weights <- result$solution[
    weight_indices
  ]

  asset_names <- problem$variables$asset[
    weight_indices
  ]

  if (all(is.na(asset_names))) {
    return(
      unname(weights)
    )
  }

  if (anyNA(asset_names)) {
    cli::cli_abort(
      "Internal error: optimized asset identity is inconsistent."
    )
  }

  stats::setNames(
    unname(weights),
    asset_names
  )
}


rba_validate_roi_problem <- function(
    problem
) {
  if (
    !is.list(problem) ||
    !inherits(problem$op, "OP") ||
    !is.data.frame(problem$variables)
  ) {
    cli::cli_abort(
      "{.arg problem} must be an internal RBA optimization problem."
    )
  }

  required_columns <- c(
    "index",
    "role",
    "asset"
  )

  if (
    !all(
      required_columns %in%
      names(problem$variables)
    )
  ) {
    cli::cli_abort(
      "Internal error: optimization variable metadata is incomplete."
    )
  }

  invisible(NULL)
}


rba_validate_roi_solver <- function(
    solver
) {
  if (
    !is.character(solver) ||
    length(solver) != 1L ||
    is.na(solver) ||
    !nzchar(solver)
  ) {
    cli::cli_abort(
      "{.arg solver} must be a single non-empty character value."
    )
  }

  invisible(NULL)
}


rba_validate_roi_primal_solution <- function(
    primal,
    objective_value,
    problem,
    solver
) {
  n_variables <- nrow(
    problem$variables
  )

  valid_primal <- is.numeric(primal) &&
    length(primal) == n_variables &&
    all(is.finite(primal))

  valid_objective <- is.numeric(objective_value) &&
    length(objective_value) == 1L &&
    is.finite(objective_value)

  if (!valid_primal || !valid_objective) {
    cli::cli_abort(
      "Solver {.val {solver}} reported success but returned an invalid solution.",
      class = "rba_solver_invalid_solution"
    )
  }

  invisible(NULL)
}


rba_roi_require_solver <- function(
    solver
) {
  ROI::ROI_require_solver(
    solver,
    warn = -1L
  )
}


rba_roi_applicable_solvers <- function(
    op
) {
  ROI::ROI_applicable_solvers(
    op
  )
}


rba_roi_solve <- function(
    op,
    solver,
    control
) {
  ROI::ROI_solve(
    op,
    solver = solver,
    control = control
  )
}


rba_roi_solution <- function(
    x,
    type
) {
  ROI::solution(
    x,
    type = type
  )
}

rba_build_roi_quadratic_maximum_return_problem <- function(
    compiled,
    expected_returns
) {
  roi_base <- rba_build_roi_base(
    compiled
  )

  rba_validate_roi_expected_returns(
    compiled = compiled,
    expected_returns = expected_returns
  )

  objective <- rba_build_roi_quadratic_return_objective(
    compiled = compiled,
    expected_returns = expected_returns
  )

  op <- ROI::OP(
    objective = objective,
    constraints = roi_base$constraints,
    bounds = roi_base$bounds,
    maximum = TRUE
  )

  list(
    op = op,
    variables = roi_base$variables,
    metadata = c(
      roi_base$metadata,
      list(
        task = "maximum_decision_return",
        target = NULL,
        problem_type = "quadratic_program"
      )
    )
  )
}


rba_build_roi_quadratic_return_objective <- function(
    compiled,
    expected_returns
) {
  n_variables <- compiled$metadata$n_variables
  weight_indices <- rba_roi_weight_indices(
    compiled
  )

  variable_names <- rba_roi_variable_names(
    compiled
  )

  quadratic <- matrix(
    0,
    nrow = n_variables,
    ncol = n_variables
  )

  linear <- numeric(
    n_variables
  )

  linear[weight_indices] <- unname(
    expected_returns
  )

  ROI::Q_objective(
    Q = quadratic,
    L = linear,
    names = variable_names
  )
}
