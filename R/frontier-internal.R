rba_frontier_model_levels <- function() {
  c(
    "sample",
    "bayesian",
    "robust"
  )
}


rba_frontier_bayesian_covariance <- function(fit) {
  posterior_covariance <- fit$posterior$covariance
  covariance_strength <- fit$posterior$covariance_strength
  n_assets <- length(fit$posterior$mean)

  scale <- covariance_strength /
    (covariance_strength + n_assets + 1)

  covariance <- scale * posterior_covariance

  dimnames(covariance) <- dimnames(posterior_covariance)

  covariance
}


rba_validate_frontier_robustness <- function(fit, robustness) {
  if (!inherits(fit, "rba_fit")) {
    cli::cli_abort(
      "{.arg fit} must be an {.cls rba_fit} object."
    )
  }

  if (!inherits(robustness, "rba_robustness")) {
    cli::cli_abort(
      "{.arg robustness} must be an {.cls rba_robustness} object."
    )
  }

  fit_assets <- names(fit$posterior$mean)
  robustness_assets <- names(robustness$mean$center)

  if (!identical(fit_assets, robustness_assets)) {
    cli::cli_abort(
      c(
        "{.arg fit} and {.arg robustness} have incompatible assets.",
        "i" = "Asset names and order must match exactly."
      )
    )
  }

  if (
    !identical(
      unname(fit$posterior$mean),
      unname(robustness$mean$center)
    )
  ) {
    cli::cli_abort(
      c(
        "{.arg robustness} is incompatible with {.arg fit}.",
        "i" = "The robust mean center does not match the posterior mean."
      )
    )
  }

  if (
    !identical(
      fit$posterior$mean_strength,
      robustness$posterior$mean_strength
    )
  ) {
    cli::cli_abort(
      c(
        "{.arg robustness} is incompatible with {.arg fit}.",
        "i" = "Posterior mean strengths do not match."
      )
    )
  }

  if (
    !identical(
      fit$posterior$covariance_strength,
      robustness$posterior$covariance_strength
    )
  ) {
    cli::cli_abort(
      c(
        "{.arg robustness} is incompatible with {.arg fit}.",
        "i" = "Posterior covariance strengths do not match."
      )
    )
  }

  bayesian_covariance <- rba_frontier_bayesian_covariance(
    fit
  )

  if (
    !identical(
      unname(bayesian_covariance),
      unname(robustness$covariance$center)
    )
  ) {
    cli::cli_abort(
      c(
        "{.arg robustness} is incompatible with {.arg fit}.",
        "i" = paste0(
          "The robust covariance center does not match ",
          "the posterior mode."
        )
      )
    )
  }

  invisible(NULL)
}


rba_frontier_specifications <- function(fit, robustness) {
  rba_validate_frontier_robustness(
    fit = fit,
    robustness = robustness
  )

  sample <- list(
    model = "sample",
    problem_family = "mean_variance",
    expected_returns = fit$sample$mean,
    covariance = fit$sample$covariance
  )

  bayesian <- list(
    model = "bayesian",
    problem_family = "mean_variance",
    expected_returns = fit$posterior$mean,
    covariance = rba_frontier_bayesian_covariance(fit)
  )

  robust <- list(
    model = "robust",
    problem_family = "robust",
    mean_center = robustness$mean$center,
    mean_dispersion = robustness$mean$dispersion,
    mean_radius = robustness$mean$radius
  )

  specifications <- list(
    sample = sample,
    bayesian = bayesian,
    robust = robust
  )

  class(specifications) <- c(
    "rba_frontier_specifications",
    "list"
  )

  specifications
}


rba_validate_frontier_n_points <- function(n_points) {
  valid <- is.numeric(n_points) &&
    length(n_points) == 1L &&
    !is.na(n_points) &&
    is.finite(n_points) &&
    n_points == floor(n_points) &&
    n_points >= 2 &&
    n_points <= .Machine$integer.max

  if (!valid) {
    cli::cli_abort(
      paste0(
        "{.arg n_points} must be a single integer-like value ",
        "greater than or equal to 2."
      )
    )
  }

  as.integer(n_points)
}


rba_frontier_solver_families <- function() {
  c(
    "mean_variance",
    "robust"
  )
}


rba_validate_frontier_solvers <- function(solvers) {
  families <- rba_frontier_solver_families()

  if (
    !is.character(solvers) ||
    length(solvers) != length(families)
  ) {
    cli::cli_abort(
      c(
        paste0(
          "{.arg solvers} must be a named character vector ",
          "with exactly two entries."
        ),
        "i" = paste0(
          "Required names are {.val mean_variance} ",
          "and {.val robust}."
        )
      )
    )
  }

  solver_names <- names(solvers)

  valid_names <- !is.null(solver_names) &&
    !anyNA(solver_names) &&
    all(nzchar(solver_names)) &&
    !anyDuplicated(solver_names)

  if (!valid_names) {
    cli::cli_abort(
      c(
        "{.arg solvers} must have unique, non-missing names.",
        "i" = paste0(
          "Required names are {.val mean_variance} ",
          "and {.val robust}."
        )
      )
    )
  }

  if (!setequal(solver_names, families)) {
    missing <- setdiff(
      families,
      solver_names
    )

    unknown <- setdiff(
      solver_names,
      families
    )

    message <- c(
      "{.arg solvers} must define exactly the supported solver families."
    )

    if (length(missing) > 0L) {
      message <- c(
        message,
        "x" = paste0(
          "Missing: ",
          paste0(
            "`",
            missing,
            "`",
            collapse = ", "
          ),
          "."
        )
      )
    }

    if (length(unknown) > 0L) {
      message <- c(
        message,
        "x" = paste0(
          "Unknown: ",
          paste0(
            "`",
            unknown,
            "`",
            collapse = ", "
          ),
          "."
        )
      )
    }

    cli::cli_abort(
      message
    )
  }

  if (anyNA(solvers) || any(!nzchar(solvers))) {
    cli::cli_abort(
      paste0(
        "{.arg solvers} must contain non-missing, ",
        "non-empty solver names."
      )
    )
  }

  solvers[
    families
  ]
}


rba_validate_frontier_control <- function(control) {
  families <- rba_frontier_solver_families()

  if (!is.list(control)) {
    cli::cli_abort(
      "{.arg control} must be a list."
    )
  }

  empty_control <- stats::setNames(
    rep(
      list(list()),
      length(families)
    ),
    families
  )

  if (length(control) == 0L) {
    return(empty_control)
  }

  control_names <- names(control)

  valid_names <- !is.null(control_names) &&
    !anyNA(control_names) &&
    all(nzchar(control_names)) &&
    !anyDuplicated(control_names)

  if (!valid_names) {
    cli::cli_abort(
      c(
        "{.arg control} must be a named list.",
        "i" = paste0(
          "Supported names are ",
          "{.val mean_variance} and {.val robust}."
        )
      )
    )
  }

  unknown <- setdiff(
    control_names,
    families
  )

  if (length(unknown) > 0L) {
    cli::cli_abort(
      c(
        "{.arg control} contains unsupported solver families.",
        "x" = paste0(
          "Unknown: ",
          paste0(
            "`",
            unknown,
            "`",
            collapse = ", "
          ),
          "."
        )
      )
    )
  }

  valid_elements <- vapply(
    control,
    is.list,
    logical(1)
  )

  if (!all(valid_elements)) {
    cli::cli_abort(
      "Each supplied element of {.arg control} must itself be a list."
    )
  }

  out <- empty_control

  for (family in families) {
    value <- control[[family]]

    out[[family]] <- if (is.null(value)) {
      list()
    } else {
      value
    }
  }

  out
}


rba_frontier_solver_configuration <- function(
    specification,
    solvers,
    control
) {
  family <- specification$problem_family
  families <- rba_frontier_solver_families()

  if (
    !is.character(family) ||
    length(family) != 1L ||
    !family %in% families
  ) {
    cli::cli_abort(
      "Frontier specification has an invalid problem family."
    )
  }

  list(
    solver = solvers[[family]],
    control = control[[family]]
  )
}


rba_validate_frontier_weights <- function(weights, assets) {
  if (!is.numeric(weights)) {
    cli::cli_abort(
      "{.arg weights} must be numeric."
    )
  }

  if (length(weights) != length(assets)) {
    cli::cli_abort(
      c(
        "{.arg weights} has an incompatible length.",
        "i" = paste0(
          "Expected ",
          length(assets),
          " weights, but received ",
          length(weights),
          "."
        )
      )
    )
  }

  if (any(!is.finite(weights))) {
    cli::cli_abort(
      "{.arg weights} must contain only finite values."
    )
  }

  weight_names <- names(weights)

  if (!is.null(assets)) {
    if (!identical(weight_names, assets)) {
      cli::cli_abort(
        c(
          "{.arg weights} has incompatible assets.",
          "i" = "Asset names and order must match exactly."
        )
      )
    }
  } else if (!is.null(weight_names)) {
    cli::cli_abort(
      c(
        paste0(
          "{.arg weights} has names but the frontier ",
          "specification is unnamed."
        ),
        "i" = "Asset identity must remain consistent."
      )
    )
  }

  weights
}


rba_frontier_evaluation <- function(
    decision_return,
    decision_variance,
    nominal_return = NA_real_,
    nominal_variance = NA_real_
) {
  values <- list(
    decision_return = decision_return,
    decision_variance = decision_variance,
    nominal_return = nominal_return,
    nominal_variance = nominal_variance
  )

  valid <- vapply(
    values,
    function(value) {
      is.numeric(value) &&
        length(value) == 1L &&
        (
          is.na(value) ||
            is.finite(value)
        )
    },
    logical(1)
  )

  if (!all(valid)) {
    cli::cli_abort(
      "Frontier economic evaluation produced invalid values."
    )
  }

  decision_return <- as.numeric(decision_return)
  decision_variance <- as.numeric(decision_variance)
  nominal_return <- as.numeric(nominal_return)
  nominal_variance <- as.numeric(nominal_variance)

  if (decision_variance < 0) {
    cli::cli_abort(
      "Frontier economic evaluation produced a negative decision variance."
    )
  }

  if (!is.na(nominal_variance) && nominal_variance < 0) {
    cli::cli_abort(
      "Frontier economic evaluation produced a negative nominal variance."
    )
  }

  list(
    decision_return = decision_return,
    decision_variance = decision_variance,
    decision_volatility = sqrt(
      decision_variance
    ),
    nominal_return = nominal_return,
    nominal_variance = nominal_variance,
    nominal_volatility = if (is.na(nominal_variance)) {
      NA_real_
    } else {
      sqrt(
        nominal_variance
      )
    }
  )
}


rba_frontier_mean_variance_evaluation <- function(
    specification,
    weights
) {
  if (
    !identical(
      specification$problem_family,
      "mean_variance"
    )
  ) {
    cli::cli_abort(
      "Frontier specification is not a mean-variance problem."
    )
  }

  expected_returns <- specification$expected_returns
  covariance <- specification$covariance
  assets <- names(expected_returns)

  weights <- rba_validate_frontier_weights(
    weights = weights,
    assets = assets
  )

  decision_return <- crossprod(
    weights,
    expected_returns
  )

  decision_variance <- crossprod(
    weights,
    covariance %*% weights
  )

  rba_frontier_evaluation(
    decision_return = decision_return,
    decision_variance = decision_variance
  )
}

rba_frontier_robust_evaluation <- function(
    specification,
    robustness,
    weights
) {
  if (
    !identical(
      specification$problem_family,
      "robust"
    )
  ) {
    cli::cli_abort(
      "Frontier specification is not a robust problem."
    )
  }

  assets <- names(
    specification$mean_center
  )

  weights <- rba_validate_frontier_weights(
    weights = weights,
    assets = assets
  )

  worst_case <- rba_worst_case(
    robustness = robustness,
    weights = weights
  )

  rba_frontier_evaluation(
    decision_return = worst_case$mean$worst_case_value,
    decision_variance = worst_case$covariance$worst_case_value,
    nominal_return = worst_case$mean$center_value,
    nominal_variance = worst_case$covariance$center_value
  )
}


rba_frontier_portfolio_evaluation <- function(
    specification,
    weights,
    robustness = NULL
) {
  family <- specification$problem_family

  if (identical(family, "mean_variance")) {
    return(
      rba_frontier_mean_variance_evaluation(
        specification = specification,
        weights = weights
      )
    )
  }

  if (identical(family, "robust")) {
    if (is.null(robustness)) {
      cli::cli_abort(
        paste0(
          "{.arg robustness} is required to evaluate ",
          "a robust frontier portfolio."
        )
      )
    }

    return(
      rba_frontier_robust_evaluation(
        specification = specification,
        robustness = robustness,
        weights = weights
      )
    )
  }

  cli::cli_abort(
    "Frontier specification has an invalid problem family."
  )
}

rba_frontier_minimum_risk_problem <- function(
    specification,
    compiled
) {
  family <- specification$problem_family

  if (identical(family, "mean_variance")) {
    return(
      rba_build_roi_mean_variance_problem(
        compiled = compiled,
        expected_returns = specification$expected_returns,
        covariance = specification$covariance,
        target = NULL
      )
    )
  }

  if (identical(family, "robust")) {
    return(
      rba_build_roi_robust_problem(
        compiled = compiled,
        mean_center = specification$mean_center,
        mean_dispersion = specification$mean_dispersion,
        mean_radius = specification$mean_radius,
        target = NULL
      )
    )
  }

  cli::cli_abort(
    "Frontier specification has an invalid problem family."
  )
}


rba_frontier_require_optimal <- function(
    result,
    specification,
    task
) {
  if (identical(result$status, "optimal")) {
    return(invisible(NULL))
  }

  model <- specification$model
  status <- result$status

  cli::cli_abort(
    c(
      paste0(
        "The {.val {model}} {.strong {task}} problem ",
        "could not be solved optimally."
      ),
      "x" = "Solver status: {.val {status}}."
    ),
    class = "rba_frontier_structural_failure"
  )
}


rba_frontier_minimum_risk <- function(
    specification,
    compiled,
    solver,
    control = list(),
    robustness = NULL
) {
  if (
    identical(
      specification$problem_family,
      "robust"
    ) &&
    is.null(robustness)
  ) {
    cli::cli_abort(
      paste0(
        "{.arg robustness} is required to solve ",
        "a robust minimum-risk problem."
      )
    )
  }

  problem <- rba_frontier_minimum_risk_problem(
    specification = specification,
    compiled = compiled
  )

  result <- rba_solve_roi_problem(
    problem = problem,
    solver = solver,
    control = control
  )

  rba_frontier_require_optimal(
    result = result,
    specification = specification,
    task = "minimum-risk"
  )

  weights <- rba_extract_roi_weights(
    result = result,
    problem = problem
  )

  evaluation <- rba_frontier_portfolio_evaluation(
    specification = specification,
    weights = weights,
    robustness = robustness
  )

  list(
    model = specification$model,
    task = "minimum_risk",
    target_start = evaluation$decision_return,
    weights = weights,
    evaluation = evaluation,
    status = result$status,
    raw_status = result$raw_status,
    solver = result$solver
  )
}

rba_frontier_maximum_return_problem <- function(
    specification,
    compiled
) {
  family <- specification$problem_family

  if (identical(family, "mean_variance")) {
    return(
      rba_build_roi_quadratic_maximum_return_problem(
        compiled = compiled,
        expected_returns = specification$expected_returns
      )
    )
  }

  if (identical(family, "robust")) {
    return(
      rba_build_roi_robust_maximum_return_problem(
        compiled = compiled,
        mean_center = specification$mean_center,
        mean_dispersion = specification$mean_dispersion,
        mean_radius = specification$mean_radius
      )
    )
  }

  cli::cli_abort(
    "Frontier specification has an invalid problem family."
  )
}


rba_frontier_require_finite_maximum_return <- function(
    result,
    specification
) {
  if (identical(result$status, "optimal")) {
    return(invisible(NULL))
  }

  model <- specification$model

  if (identical(result$status, "unbounded")) {
    cli::cli_abort(
      c(
        paste0(
          "The maximum decision return for the {.val {model}} ",
          "frontier is unbounded under the supplied constraints."
        ),
        "i" = paste0(
          "Add portfolio constraints that bound the feasible ",
          "return set."
        )
      ),
      class = c(
        "rba_frontier_unbounded_return",
        "rba_frontier_structural_failure"
      )
    )
  }

  rba_frontier_require_optimal(
    result = result,
    specification = specification,
    task = "maximum-return"
  )
}


rba_frontier_maximum_return <- function(
    specification,
    compiled,
    solver,
    control = list(),
    robustness = NULL
) {
  if (
    identical(
      specification$problem_family,
      "robust"
    ) &&
    is.null(robustness)
  ) {
    cli::cli_abort(
      paste0(
        "{.arg robustness} is required to solve ",
        "a robust maximum-return problem."
      )
    )
  }

  problem <- rba_frontier_maximum_return_problem(
    specification = specification,
    compiled = compiled
  )

  result <- rba_solve_roi_problem(
    problem = problem,
    solver = solver,
    control = control
  )

  rba_frontier_require_finite_maximum_return(
    result = result,
    specification = specification
  )

  weights <- rba_extract_roi_weights(
    result = result,
    problem = problem
  )

  evaluation <- rba_frontier_portfolio_evaluation(
    specification = specification,
    weights = weights,
    robustness = robustness
  )

  list(
    model = specification$model,
    task = "maximum_decision_return",
    target_max = evaluation$decision_return,
    weights = weights,
    evaluation = evaluation,
    status = result$status,
    raw_status = result$raw_status,
    solver = result$solver
  )
}

rba_validate_frontier_target_endpoint <- function(x, arg) {
  valid <- is.numeric(x) &&
    length(x) == 1L &&
    !is.na(x) &&
    is.finite(x)

  if (!valid) {
    cli::cli_abort(
      "{.arg {arg}} must be a single finite numeric value."
    )
  }

  as.numeric(x)
}


rba_frontier_target_grid <- function(
    target_start,
    target_max,
    n_points
) {
  target_start <- rba_validate_frontier_target_endpoint(
    x = target_start,
    arg = "target_start"
  )

  target_max <- rba_validate_frontier_target_endpoint(
    x = target_max,
    arg = "target_max"
  )

  n_points <- rba_validate_frontier_n_points(
    n_points
  )

  if (target_max < target_start) {
    cli::cli_abort(
      c(
        "Frontier return range is internally inconsistent.",
        "x" = paste0(
          "{.arg target_max} is smaller than ",
          "{.arg target_start}."
        ),
        "i" = paste0(
          "The maximum-return portfolio must not have a lower ",
          "decision return than the minimum-risk portfolio."
        )
      ),
      class = c(
        "rba_frontier_inconsistent_range",
        "rba_frontier_structural_failure"
      )
    )
  }

  if (target_start == target_max) {
    return(target_start)
  }

  targets <- seq(
    from = target_start,
    to = target_max,
    length.out = n_points
  )

  targets[[1L]] <- target_start
  targets[[n_points]] <- target_max

  unname(targets)
}


rba_frontier_range <- function(
    minimum_risk,
    maximum_return,
    n_points
) {
  if (
    !is.list(minimum_risk) ||
    !identical(minimum_risk$task, "minimum_risk")
  ) {
    cli::cli_abort(
      "{.arg minimum_risk} must be an internal minimum-risk result."
    )
  }

  if (
    !is.list(maximum_return) ||
    !identical(
      maximum_return$task,
      "maximum_decision_return"
    )
  ) {
    cli::cli_abort(
      paste0(
        "{.arg maximum_return} must be an internal ",
        "maximum-return result."
      )
    )
  }

  if (!identical(
    minimum_risk$model,
    maximum_return$model
  )) {
    cli::cli_abort(
      c(
        "Frontier range results refer to different models.",
        "i" = paste0(
          "{.arg minimum_risk} and {.arg maximum_return} ",
          "must refer to the same model."
        )
      )
    )
  }

  n_points <- rba_validate_frontier_n_points(
    n_points
  )

  targets <- rba_frontier_target_grid(
    target_start = minimum_risk$target_start,
    target_max = maximum_return$target_max,
    n_points = n_points
  )

  list(
    model = minimum_risk$model,
    target_start = minimum_risk$target_start,
    target_max = maximum_return$target_max,
    targets = targets,
    n_points_requested = n_points,
    n_points_effective = length(targets),
    is_degenerate = length(targets) == 1L
  )
}

rba_frontier_point_problem <- function(
    specification,
    compiled,
    target
) {
  if (identical(specification$problem_family, "mean_variance")) {
    return(
      rba_build_roi_mean_variance_problem(
        compiled = compiled,
        expected_returns = specification$expected_returns,
        covariance = specification$covariance,
        target = target
      )
    )
  }

  if (identical(specification$problem_family, "robust")) {
    return(
      rba_build_roi_robust_problem(
        compiled = compiled,
        mean_center = specification$mean_center,
        mean_dispersion = specification$mean_dispersion,
        mean_radius = specification$mean_radius,
        target = target
      )
    )
  }

  cli::cli_abort(
    "Unknown frontier problem family {.val {specification$problem_family}}."
  )
}


rba_frontier_missing_weights <- function(compiled) {
  n_assets <- compiled$metadata$n_assets
  asset_names <- rba_roi_asset_names(compiled)

  weights <- rep(
    NA_real_,
    n_assets
  )

  if (is.null(asset_names)) {
    return(weights)
  }

  stats::setNames(
    weights,
    asset_names
  )
}


rba_frontier_missing_evaluation <- function() {
  list(
    decision_return = NA_real_,
    decision_variance = NA_real_,
    decision_volatility = NA_real_,
    nominal_return = NA_real_,
    nominal_variance = NA_real_,
    nominal_volatility = NA_real_
  )
}


rba_frontier_point <- function(
    specification,
    compiled,
    target,
    solver,
    control = list(),
    robustness = NULL
) {
  valid_target <- is.numeric(target) &&
    is.null(dim(target)) &&
    length(target) == 1L &&
    is.finite(target)

  if (!valid_target) {
    cli::cli_abort(
      "{.arg target} must be a single finite numeric value."
    )
  }

  if (
    identical(specification$problem_family, "robust") &&
    is.null(robustness)
  ) {
    cli::cli_abort(
      "{.arg robustness} is required for robust frontier points."
    )
  }

  problem <- rba_frontier_point_problem(
    specification = specification,
    compiled = compiled,
    target = target
  )

  result <- rba_solve_roi_problem(
    problem = problem,
    solver = solver,
    control = control
  )

  if (!identical(result$status, "optimal")) {
    return(
      list(
        model = specification$model,
        task = "frontier_point",
        target = target,
        weights = rba_frontier_missing_weights(compiled),
        evaluation = rba_frontier_missing_evaluation(),
        status = result$status,
        raw_status = result$raw_status,
        solver = result$solver
      )
    )
  }

  weights <- rba_extract_roi_weights(
    result = result,
    problem = problem
  )

  evaluation <- rba_frontier_portfolio_evaluation(
    specification = specification,
    weights = weights,
    robustness = robustness
  )

  list(
    model = specification$model,
    task = "frontier_point",
    target = target,
    weights = weights,
    evaluation = evaluation,
    status = result$status,
    raw_status = result$raw_status,
    solver = result$solver
  )
}

rba_frontier_minimum_risk_point <- function(minimum_risk) {
  if (
    !is.list(minimum_risk) ||
    !identical(minimum_risk$task, "minimum_risk")
  ) {
    cli::cli_abort(
      "{.arg minimum_risk} must be a minimum-risk frontier result."
    )
  }

  list(
    model = minimum_risk$model,
    task = "frontier_point",
    target = minimum_risk$target_start,
    weights = minimum_risk$weights,
    evaluation = minimum_risk$evaluation,
    status = minimum_risk$status,
    raw_status = minimum_risk$raw_status,
    solver = minimum_risk$solver
  )
}


rba_frontier_model <- function(
    specification,
    compiled,
    n_points,
    solver,
    control = list(),
    robustness = NULL
) {
  if (
    identical(specification$problem_family, "robust") &&
    is.null(robustness)
  ) {
    cli::cli_abort(
      "{.arg robustness} is required for a robust frontier."
    )
  }

  minimum_risk <- rba_frontier_minimum_risk(
    specification = specification,
    compiled = compiled,
    solver = solver,
    control = control,
    robustness = robustness
  )

  maximum_return <- rba_frontier_maximum_return(
    specification = specification,
    compiled = compiled,
    solver = solver,
    control = control,
    robustness = robustness
  )

  frontier_range <- rba_frontier_range(
    minimum_risk = minimum_risk,
    maximum_return = maximum_return,
    n_points = n_points
  )

  first_point <- rba_frontier_minimum_risk_point(
    minimum_risk
  )

  if (frontier_range$is_degenerate) {
    points <- list(
      first_point
    )
  } else {
    remaining_points <- lapply(
      frontier_range$targets[-1L],
      function(target) {
        rba_frontier_point(
          specification = specification,
          compiled = compiled,
          target = target,
          solver = solver,
          control = control,
          robustness = robustness
        )
      }
    )

    points <- c(
      list(first_point),
      remaining_points
    )
  }

  list(
    model = specification$model,
    range = frontier_range,
    points = points,
    minimum_risk = minimum_risk,
    maximum_return = maximum_return,
    solver = solver,
    control = control
  )
}

rba_frontier_model_assets <- function(frontier_model) {
  points <- frontier_model$points

  if (!is.list(points) || length(points) == 0L) {
    cli::cli_abort(
      "{.arg frontier_model} must contain at least one frontier point."
    )
  }

  assets <- names(
    points[[1L]]$weights
  )

  valid_assets <- !is.null(assets) &&
    length(assets) > 0L &&
    !anyNA(assets) &&
    all(nzchar(assets)) &&
    !anyDuplicated(assets)

  if (!valid_assets) {
    cli::cli_abort(
      "Frontier point weights must have unique, non-missing asset names."
    )
  }

  same_assets <- vapply(
    points,
    function(point) {
      identical(
        names(point$weights),
        assets
      )
    },
    logical(1)
  )

  if (!all(same_assets)) {
    cli::cli_abort(
      "All frontier points must preserve the same asset identity and order."
    )
  }

  assets
}


rba_frontier_model_points_table <- function(frontier_model) {
  points <- frontier_model$points
  model <- frontier_model$model

  rba_frontier_model_assets(
    frontier_model
  )

  valid_models <- vapply(
    points,
    function(point) {
      identical(
        point$model,
        model
      )
    },
    logical(1)
  )

  if (!all(valid_models)) {
    cli::cli_abort(
      "All frontier points must belong to model {.val {model}}."
    )
  }

  valid_tasks <- vapply(
    points,
    function(point) {
      identical(
        point$task,
        "frontier_point"
      )
    },
    logical(1)
  )

  if (!all(valid_tasks)) {
    cli::cli_abort(
      "All entries must be frontier-point results."
    )
  }

  metric <- function(name) {
    vapply(
      points,
      function(point) {
        point$evaluation[[name]]
      },
      numeric(1)
    )
  }

  tibble::tibble(
    model = rep(
      model,
      length(points)
    ),
    point = seq_along(points),
    target = vapply(
      points,
      function(point) {
        point$target
      },
      numeric(1)
    ),
    decision_return = metric(
      "decision_return"
    ),
    decision_variance = metric(
      "decision_variance"
    ),
    decision_volatility = metric(
      "decision_volatility"
    ),
    nominal_return = metric(
      "nominal_return"
    ),
    nominal_variance = metric(
      "nominal_variance"
    ),
    nominal_volatility = metric(
      "nominal_volatility"
    ),
    status = vapply(
      points,
      function(point) {
        point$status
      },
      character(1)
    ),
    raw_status = lapply(
      points,
      function(point) {
        point$raw_status
      }
    )
  )
}


rba_frontier_model_weights_table <- function(frontier_model) {
  points <- frontier_model$points

  assets <- rba_frontier_model_assets(
    frontier_model
  )

  n_points <- length(points)
  n_assets <- length(assets)

  weights <- unlist(
    lapply(
      points,
      function(point) {
        unname(
          point$weights
        )
      }
    ),
    use.names = FALSE
  )

  tibble::tibble(
    model = rep(
      frontier_model$model,
      n_points * n_assets
    ),
    point = rep(
      seq_len(n_points),
      each = n_assets
    ),
    asset = rep(
      assets,
      times = n_points
    ),
    weight = weights
  )
}
