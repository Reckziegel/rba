rba_validate_frontier_constraints <- function(fit, constraints) {
  if (!inherits(constraints, "rba_constraints")) {
    cli::cli_abort(
      "{.arg constraints} must be an {.cls rba_constraints} object."
    )
  }

  fit_assets <- names(
    fit$posterior$mean
  )

  constraint_assets <- constraints$asset_names

  fit_n_assets <- length(
    fit$posterior$mean
  )

  constraint_n_assets <- constraints$metadata$n_assets

  if (!identical(constraint_n_assets, fit_n_assets)) {
    cli::cli_abort(c(
      "The asset universes in {.arg fit} and {.arg constraints} differ.",
      "i" = "{.arg fit} contains {fit_n_assets} assets.",
      "x" = "{.arg constraints} contains {constraint_n_assets} assets."
    ))
  }

  if (
    is.null(fit_assets) &&
    is.null(constraint_assets)
  ) {
    return(
      invisible(constraints)
    )
  }

  if (!identical(constraint_assets, fit_assets)) {
    cli::cli_abort(
      paste0(
        "The assets in {.arg constraints} must match the assets in ",
        "{.arg fit} exactly and in the same order."
      )
    )
  }

  invisible(constraints)
}


rba_frontier_ranges_table <- function(frontier_models) {
  models <- names(frontier_models)

  tibble::tibble(
    model = models,
    target_start = vapply(
      frontier_models,
      function(frontier_model) {
        frontier_model$range$target_start
      },
      numeric(1),
      USE.NAMES = FALSE
    ),
    target_max = vapply(
      frontier_models,
      function(frontier_model) {
        frontier_model$range$target_max
      },
      numeric(1),
      USE.NAMES = FALSE
    ),
    n_points_requested = vapply(
      frontier_models,
      function(frontier_model) {
        frontier_model$range$n_points_requested
      },
      integer(1),
      USE.NAMES = FALSE
    ),
    n_points_effective = vapply(
      frontier_models,
      function(frontier_model) {
        frontier_model$range$n_points_effective
      },
      integer(1),
      USE.NAMES = FALSE
    ),
    is_degenerate = vapply(
      frontier_models,
      function(frontier_model) {
        frontier_model$range$is_degenerate
      },
      logical(1),
      USE.NAMES = FALSE
    )
  )
}


#' Compute sample, Bayesian, and robust Bayesian frontiers
#'
#' Computes three efficient frontiers from an [`rba_fit`] object using the
#' same admissible portfolio set:
#'
#' - the sample mean-variance frontier;
#' - the Bayesian nominal mean-variance frontier;
#' - the robust Bayesian frontier.
#'
#' Each frontier determines its own economically relevant return interval.
#' The lower endpoint is the decision return of the corresponding
#' minimum-risk portfolio, while the upper endpoint is the maximum attainable
#' decision return under the supplied constraints.
#'
#' The sample frontier uses the sample mean and sample covariance. The
#' Bayesian frontier uses the posterior mean and the posterior modal
#' covariance. The robust frontier uses the uncertainty sets supplied through
#' `robustness` and evaluates optimized portfolios through
#' [`rba_worst_case()`].
#'
#' Solver output is used only to identify optimal portfolio weights. Public
#' return and risk measures are always recomputed by the economic layer of
#' `rba` and never taken from solver objectives or auxiliary variables.
#'
#' @param fit An [`rba_fit`] object.
#' @param constraints An [`rba_constraints`] object. Its assets must match
#'   those in `fit` exactly and in the same order.
#' @param robustness An [`rba_robustness`] object created from `fit`.
#' @param n_points Number of requested points for each non-degenerate
#'   frontier. Must be an integer-like scalar greater than or equal to `2`.
#'   Defaults to `25L`.
#' @param solvers Named character vector defining the ROI solver for each
#'   numerical problem family. It must contain exactly `"mean_variance"` and
#'   `"robust"`.
#' @param control Named list of solver controls by numerical problem family.
#'   An empty list is expanded internally to empty controls for both
#'   `"mean_variance"` and `"robust"`.
#'
#' @return An object of class `rba_frontier` containing:
#'
#' - `points`: a tidy table with one row per frontier portfolio;
#' - `weights`: a tidy long table of portfolio weights;
#' - `assets`: asset names in their original order;
#' - `constraints`: the original portfolio constraints;
#' - `solvers`: normalized solver configuration;
#' - `control`: normalized solver controls;
#' - `metadata`: frontier ranges and effective point counts;
#' - `call`: the matched function call.
#'
#' Non-optimal individual frontier points are retained with their requested
#' target and solver status, while portfolio weights and economic measures are
#' recorded as missing. Structural failures required to define a frontier,
#' such as an unbounded maximum return, abort the computation.
#'
#' @export
rba_frontier <- function(
    fit,
    constraints,
    robustness,
    n_points = 25L,
    solvers,
    control = list()
) {
  call <- match.call()

  rba_validate_frontier_robustness(
    fit = fit,
    robustness = robustness
  )

  rba_validate_frontier_constraints(
    fit = fit,
    constraints = constraints
  )

  n_points <- rba_validate_frontier_n_points(
    n_points
  )

  solvers <- rba_validate_frontier_solvers(
    solvers
  )

  control <- rba_validate_frontier_control(
    control
  )

  compiled <- rba_compile_constraints(
    constraints
  )

  specifications <- rba_frontier_specifications(
    fit = fit,
    robustness = robustness
  )

  model_levels <- rba_frontier_model_levels()

  frontier_models <- lapply(
    model_levels,
    function(model) {
      specification <- specifications[[model]]

      configuration <- rba_frontier_solver_configuration(
        specification = specification,
        solvers = solvers,
        control = control
      )

      model_robustness <- if (identical(model, "robust")) {
        robustness
      } else {
        NULL
      }

      rba_frontier_model(
        specification = specification,
        compiled = compiled,
        n_points = n_points,
        solver = configuration$solver,
        control = configuration$control,
        robustness = model_robustness
      )
    }
  )

  names(frontier_models) <- model_levels

  points <- frontier_models |>
    lapply(rba_frontier_model_points_table) |>
    dplyr::bind_rows()

  weights <- frontier_models |>
    lapply(rba_frontier_model_weights_table) |>
    dplyr::bind_rows()

  metadata <- list(
    ranges = rba_frontier_ranges_table(
      frontier_models
    )
  )

  structure(
    list(
      points = points,
      weights = weights,
      assets = names(fit$posterior$mean),
      constraints = constraints,
      solvers = solvers,
      control = control,
      metadata = metadata,
      call = call
    ),
    class = "rba_frontier"
  )
}
