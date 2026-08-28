resolve_constraint_assets <- function(assets) {

  if (is.matrix(assets) || is.data.frame(assets)) {
    assets_matrix <- as_returns_matrix(
      returns = assets,
      arg = "assets"
    )

    return(
      list(
        n_assets = ncol(assets_matrix),
        asset_names = colnames(assets_matrix)
      )
    )
  }

  if (is.character(assets)) {
    if (length(assets) == 0L) {
      cli::cli_abort(
        "{.arg assets} must contain at least one asset."
      )
    }

    validate_returns_asset_names(
      asset_names = assets,
      arg = "assets"
    )

    return(
      list(
        n_assets = length(assets),
        asset_names = assets
      )
    )
  }

  is_asset_count <- is.numeric(assets) &&
    is.null(dim(assets)) &&
    is.null(names(assets)) &&
    length(assets) == 1L &&
    is.finite(assets) &&
    assets >= 1 &&
    assets <= .Machine$integer.max &&
    assets == floor(assets)

  if (is_asset_count) {
    return(
      list(
        n_assets = as.integer(assets),
        asset_names = NULL
      )
    )
  }

  cli::cli_abort(c(
    "{.arg assets} must define a valid asset universe.",
    "i" = paste(
      "Supply a numeric matrix or data frame, a character vector",
      "of asset names, or a positive integer number of assets."
    )
  ))
}


validate_constraint_flag <- function(x, arg) {

  if (!is.logical(x) || length(x) != 1L || is.na(x)) {

    cli::cli_abort(
      "{.arg {arg}} must be a single `TRUE` or `FALSE` value."
    )
  }

  x

}


normalize_constraint_bound <- function(
    bound,
    n_assets,
    asset_names,
    arg,
    default
) {
  if (is.null(bound)) {
    output <- rep(
      default,
      n_assets
    )

    if (!is.null(asset_names)) {
      names(output) <- asset_names
    }

    return(output)
  }

  if (
    !is.numeric(bound) ||
    !is.null(dim(bound))
  ) {
    cli::cli_abort(
      "{.arg {arg}} must be `NULL` or a numeric vector."
    )
  }

  if (
    length(bound) != 1L &&
    length(bound) != n_assets
  ) {
    cli::cli_abort(c(
      "{.arg {arg}} must have length 1 or {n_assets}.",
      "x" = "It has length {length(bound)}."
    ))
  }

  if (!all(is.finite(bound))) {
    cli::cli_abort(
      "{.arg {arg}} must contain only finite values."
    )
  }

  bound_names <- names(bound)

  if (!is.null(bound_names)) {
    if (is.null(asset_names)) {
      cli::cli_abort(c(
        "Named {.arg {arg}} cannot be matched to the asset universe.",
        "x" = "The asset universe does not contain names."
      ))
    }

    if (
      length(bound) != n_assets ||
      !identical(bound_names, asset_names)
    ) {
      cli::cli_abort(c(
        "Names of {.arg {arg}} must match the asset names exactly.",
        "i" = "Asset order is part of the contract and is not reordered."
      ))
    }
  }

  if (length(bound) == 1L) {
    output <- rep(
      unname(bound),
      n_assets
    )
  } else {
    output <- unname(bound)
  }

  if (!is.null(asset_names)) {
    names(output) <- asset_names
  }

  output
}


validate_constraint_feasibility <- function(
    lower_bounds,
    upper_bounds,
    fully_invested
) {
  invalid_box <- lower_bounds > upper_bounds

  if (any(invalid_box)) {
    cli::cli_abort(
      paste(
        "Each lower bound must be less than or equal to",
        "its corresponding upper bound."
      )
    )
  }

  if (!fully_invested) {
    return(
      invisible(TRUE)
    )
  }

  minimum_exposure <- sum(
    lower_bounds
  )

  maximum_exposure <- sum(
    upper_bounds
  )

  if (minimum_exposure > 1) {
    cli::cli_abort(c(
      "The portfolio constraints are infeasible.",
      "x" = paste(
        "The lower bounds require total exposure greater than 1."
      )
    ))
  }

  if (maximum_exposure < 1) {
    cli::cli_abort(c(
      "The portfolio constraints are infeasible.",
      "x" = paste(
        "The upper bounds permit total exposure below 1."
      )
    ))
  }

  invisible(TRUE)
}


resolve_constraint_bounds <- function(
    n_assets,
    asset_names,
    fully_invested,
    long_only,
    lower_bounds = NULL,
    upper_bounds = NULL
) {
  fully_invested <- validate_constraint_flag(
    fully_invested,
    arg = "fully_invested"
  )

  long_only <- validate_constraint_flag(
    long_only,
    arg = "long_only"
  )

  lower_default <- if (long_only) {
    0
  } else {
    -Inf
  }

  resolved_lower <- normalize_constraint_bound(
    bound = lower_bounds,
    n_assets = n_assets,
    asset_names = asset_names,
    arg = "lower_bounds",
    default = lower_default
  )

  resolved_upper <- normalize_constraint_bound(
    bound = upper_bounds,
    n_assets = n_assets,
    asset_names = asset_names,
    arg = "upper_bounds",
    default = Inf
  )

  if (
    long_only &&
    !is.null(lower_bounds) &&
    any(resolved_lower < 0)
  ) {
    cli::cli_abort(c(
      "{.arg lower_bounds} is inconsistent with {.arg long_only}.",
      "x" = "Long-only portfolios cannot have negative lower bounds."
    ))
  }

  validate_constraint_feasibility(
    lower_bounds = resolved_lower,
    upper_bounds = resolved_upper,
    fully_invested = fully_invested
  )

  list(
    lower_bounds = resolved_lower,
    upper_bounds = resolved_upper
  )
}

normalize_reference_weights <- function(
    reference_weights,
    n_assets,
    asset_names
) {
  if (
    !is.numeric(reference_weights) ||
    !is.null(dim(reference_weights))
  ) {
    cli::cli_abort(
      "{.arg reference_weights} must be a numeric vector."
    )
  }

  if (length(reference_weights) != n_assets) {
    cli::cli_abort(c(
      "{.arg reference_weights} must have length {n_assets}.",
      "x" = "It has length {length(reference_weights)}."
    ))
  }

  if (!all(is.finite(reference_weights))) {
    cli::cli_abort(
      "{.arg reference_weights} must contain only finite values."
    )
  }

  reference_names <- names(reference_weights)

  if (!is.null(reference_names)) {
    if (is.null(asset_names)) {
      cli::cli_abort(c(
        paste(
          "Named {.arg reference_weights} cannot be matched",
          "to the asset universe."
        ),
        "x" = "The asset universe does not contain names."
      ))
    }

    if (!identical(reference_names, asset_names)) {
      cli::cli_abort(c(
        paste(
          "Names of {.arg reference_weights} must match",
          "the asset names exactly."
        ),
        "i" = paste(
          "Asset order is part of the contract and is not reordered."
        )
      ))
    }

    return(reference_weights)
  }

  if (!is.null(asset_names)) {
    names(reference_weights) <- asset_names
  }

  reference_weights
}


validate_turnover_limit <- function(turnover_limit) {
  is_valid <- is.numeric(turnover_limit) &&
    is.null(dim(turnover_limit)) &&
    length(turnover_limit) == 1L &&
    is.finite(turnover_limit) &&
    turnover_limit >= 0

  if (!is_valid) {
    cli::cli_abort(
      paste(
        "{.arg turnover_limit} must be a single finite",
        "non-negative number."
      )
    )
  }

  unname(turnover_limit)
}


compute_minimum_required_turnover <- function(
    reference_weights,
    lower_bounds,
    upper_bounds,
    fully_invested
) {
  required_buys <- sum(
    pmax(
      lower_bounds - reference_weights,
      0
    )
  )

  required_sells <- sum(
    pmax(
      reference_weights - upper_bounds,
      0
    )
  )

  if (!fully_invested) {
    return(
      0.5 * (
        required_buys +
          required_sells
      )
    )
  }

  net_change <- 1 - sum(
    reference_weights
  )

  total_buys <- max(
    required_buys,
    required_sells + net_change
  )

  total_sells <- total_buys - net_change

  0.5 * (
    total_buys +
      total_sells
  )
}


resolve_turnover_constraint <- function(
    reference_weights,
    turnover_limit,
    n_assets,
    asset_names,
    lower_bounds,
    upper_bounds,
    fully_invested
) {
  reference_missing <- is.null(
    reference_weights
  )

  limit_missing <- is.null(
    turnover_limit
  )

  if (reference_missing && limit_missing) {
    return(
      list(
        enabled = FALSE,
        reference_weights = NULL,
        limit = NULL,
        minimum_required = NULL
      )
    )
  }

  if (xor(reference_missing, limit_missing)) {
    cli::cli_abort(
      paste(
        "{.arg reference_weights} and {.arg turnover_limit}",
        "must be supplied together."
      )
    )
  }

  reference_weights <- normalize_reference_weights(
    reference_weights = reference_weights,
    n_assets = n_assets,
    asset_names = asset_names
  )

  turnover_limit <- validate_turnover_limit(
    turnover_limit
  )

  minimum_required <- compute_minimum_required_turnover(
    reference_weights = reference_weights,
    lower_bounds = lower_bounds,
    upper_bounds = upper_bounds,
    fully_invested = fully_invested
  )

  if (turnover_limit < minimum_required) {
    cli::cli_abort(c(
      "The turnover constraint is infeasible.",
      "x" = paste0(
        "The specified constraints require turnover of at least ",
        format(minimum_required, digits = 6, trim = TRUE),
        "."
      ),
      "i" = paste0(
        "The supplied turnover limit is ",
        format(turnover_limit, digits = 6, trim = TRUE),
        "."
      )
    ))
  }

  list(
    enabled = TRUE,
    reference_weights = reference_weights,
    limit = turnover_limit,
    minimum_required = minimum_required
  )
}

new_rba_constraints <- function(
    asset_names,
    fully_invested,
    long_only,
    lower_bounds,
    upper_bounds,
    turnover,
    n_assets
) {
  structure(
    list(
      asset_names = asset_names,
      fully_invested = fully_invested,
      long_only = long_only,
      lower_bounds = lower_bounds,
      upper_bounds = upper_bounds,
      turnover = turnover,
      metadata = list(
        n_assets = n_assets,
        representation = "portfolio_constraints"
      )
    ),
    class = "rba_constraints"
  )
}


#' Define portfolio constraints
#'
#' Creates a reusable description of the economically admissible portfolio
#' set. The object contains portfolio constraints only; it does not contain
#' statistical estimates, robustness parameters, or solver-specific matrices.
#'
#' @param assets Asset universe. It may be a numeric matrix or data frame with
#'   assets in columns, a character vector of asset names, or a positive integer
#'   giving the number of assets.
#' @param fully_invested A single logical value. If `TRUE`, portfolio weights
#'   must sum to one.
#' @param long_only A single logical value. If `TRUE`, effective lower bounds
#'   cannot be negative.
#' @param lower_bounds Optional numeric lower bounds. Supply `NULL`, a scalar,
#'   or one value per asset.
#' @param upper_bounds Optional numeric upper bounds. Supply `NULL`, a scalar,
#'   or one value per asset.
#' @param reference_weights Optional reference portfolio used to define a
#'   turnover constraint. Must be supplied together with `turnover_limit`.
#' @param turnover_limit Optional non-negative turnover limit. Turnover is
#'   defined as one half of the L1 distance between candidate and reference
#'   weights.
#'
#' @return An object of class `rba_constraints`.
#'
#' @export
rba_constraints <- function(
    assets,
    fully_invested = TRUE,
    long_only = FALSE,
    lower_bounds = NULL,
    upper_bounds = NULL,
    reference_weights = NULL,
    turnover_limit = NULL
) {
  asset_info <- resolve_constraint_assets(
    assets
  )

  bounds <- resolve_constraint_bounds(
    n_assets = asset_info$n_assets,
    asset_names = asset_info$asset_names,
    fully_invested = fully_invested,
    long_only = long_only,
    lower_bounds = lower_bounds,
    upper_bounds = upper_bounds
  )

  turnover <- resolve_turnover_constraint(
    reference_weights = reference_weights,
    turnover_limit = turnover_limit,
    n_assets = asset_info$n_assets,
    asset_names = asset_info$asset_names,
    lower_bounds = bounds$lower_bounds,
    upper_bounds = bounds$upper_bounds,
    fully_invested = fully_invested
  )

  turnover$measure <- if (turnover$enabled) {
    "half_l1"
  } else {
    NULL
  }

  new_rba_constraints(
    asset_names = asset_info$asset_names,
    fully_invested = fully_invested,
    long_only = long_only,
    lower_bounds = bounds$lower_bounds,
    upper_bounds = bounds$upper_bounds,
    turnover = turnover,
    n_assets = asset_info$n_assets
  )
}

format_constraint_number <- function(
    x,
    digits = 6L
) {
  ifelse(
    is.infinite(x),
    ifelse(
      x > 0,
      "Inf",
      "-Inf"
    ),
    trimws(
      formatC(
        x,
        digits = digits,
        format = "g"
      )
    )
  )
}


format_constraint_yes_no <- function(x) {
  if (isTRUE(x)) {
    "yes"
  } else {
    "no"
  }
}


constraint_bounds_summary <- function(x) {
  asset_names <- x$asset_names

  if (is.null(asset_names)) {
    asset_names <- paste0(
      "asset_",
      seq_len(x$metadata$n_assets)
    )
  }

  data.frame(
    asset = asset_names,
    lower = unname(x$lower_bounds),
    upper = unname(x$upper_bounds),
    stringsAsFactors = FALSE
  )
}


constraint_structure_summary <- function(x) {
  finite_lower <- is.finite(
    x$lower_bounds
  )

  finite_upper <- is.finite(
    x$upper_bounds
  )

  fixed <- finite_lower &
    finite_upper &
    x$lower_bounds == x$upper_bounds

  list(
    n_assets = x$metadata$n_assets,
    n_lower_bounded = sum(finite_lower),
    n_upper_bounded = sum(finite_upper),
    n_fixed = sum(fixed)
  )
}


#' @export
print.rba_constraints <- function(x, ...) {
  structure_info <- constraint_structure_summary(
    x
  )

  cli::cli_text("{.cls rba_constraints}")
  cli::cli_text("")

  cli::cli_text(
    "{.field Assets:} {x$metadata$n_assets}"
  )

  cli::cli_text(
    "{.field Fully invested:} {
      format_constraint_yes_no(x$fully_invested)
    }"
  )

  cli::cli_text(
    "{.field Long only:} {
      format_constraint_yes_no(x$long_only)
    }"
  )

  cli::cli_text("")

  cli::cli_text("{.strong Bounds}")

  cli::cli_text(
    "  Lower bounded: {
      structure_info$n_lower_bounded
    }/{structure_info$n_assets}"
  )

  cli::cli_text(
    "  Upper bounded: {
      structure_info$n_upper_bounded
    }/{structure_info$n_assets}"
  )

  cli::cli_text(
    "  Fixed weights: {
      structure_info$n_fixed
    }/{structure_info$n_assets}"
  )

  cli::cli_text("")

  cli::cli_text("{.strong Turnover}")

  if (!x$turnover$enabled) {
    cli::cli_text(
      "  Enabled: no"
    )
  } else {
    cli::cli_text(
      "  Enabled: yes"
    )

    cli::cli_text(
      "  Limit: {
        format_constraint_number(x$turnover$limit)
      }"
    )

    cli::cli_text(
      "  Minimum required: {
        format_constraint_number(
          x$turnover$minimum_required
        )
      }"
    )

    cli::cli_text(
      "  Measure: half L1 distance"
    )
  }

  invisible(x)
}


#' Summarize portfolio constraints
#'
#' @param object An object of class `rba_constraints`.
#' @param ... Additional arguments, currently unused.
#'
#' @return An object of class `summary_rba_constraints`.
#'
#' @export
summary.rba_constraints <- function(
    object,
    ...
) {
  structure_info <- constraint_structure_summary(
    object
  )

  turnover <- list(
    enabled = object$turnover$enabled,
    measure = object$turnover$measure,
    limit = object$turnover$limit,
    minimum_required = object$turnover$minimum_required,
    feasibility_headroom = if (
      object$turnover$enabled
    ) {
      object$turnover$limit -
        object$turnover$minimum_required
    } else {
      NULL
    },
    reference_weights = object$turnover$reference_weights
  )

  structure(
    list(
      portfolio = list(
        n_assets = object$metadata$n_assets,
        fully_invested = object$fully_invested,
        long_only = object$long_only
      ),
      bounds = constraint_bounds_summary(
        object
      ),
      bound_structure = structure_info,
      turnover = turnover,
      metadata = list(
        representation = object$metadata$representation
      )
    ),
    class = "summary_rba_constraints"
  )
}


format_constraint_bounds <- function(
    bounds,
    digits = 6L
) {
  output <- bounds

  output$lower <- format_constraint_number(
    output$lower,
    digits = digits
  )

  output$upper <- format_constraint_number(
    output$upper,
    digits = digits
  )

  names(output) <- c(
    "Asset",
    "Lower",
    "Upper"
  )

  output
}

print_constraint_bounds <- function(
    bounds,
    digits = 6L
) {
  formatted_bounds <- format_constraint_bounds(
    bounds,
    digits = digits
  )

  output <- utils::capture.output(
    print(
      formatted_bounds,
      row.names = FALSE
    )
  )

  for (line in output) {
    cli::cli_text("{line}")
  }

  invisible(formatted_bounds)
}


#' @export
print.summary_rba_constraints <- function(
    x,
    digits = 6L,
    ...
) {
  cli::cli_text("{.cls summary_rba_constraints}")
  cli::cli_text("")

  cli::cli_text("{.strong Portfolio set}")

  cli::cli_text(
    "  Assets:          {x$portfolio$n_assets}"
  )

  cli::cli_text(
    "  Fully invested:  {
      format_constraint_yes_no(
        x$portfolio$fully_invested
      )
    }"
  )

  cli::cli_text(
    "  Long only:       {
      format_constraint_yes_no(
        x$portfolio$long_only
      )
    }"
  )

  cli::cli_text("")

  cli::cli_text("{.strong Bound structure}")

  cli::cli_text(
    "  Lower bounded: {
      x$bound_structure$n_lower_bounded
    }/{x$bound_structure$n_assets}"
  )

  cli::cli_text(
    "  Upper bounded: {
      x$bound_structure$n_upper_bounded
    }/{x$bound_structure$n_assets}"
  )

  cli::cli_text(
    "  Fixed weights: {
      x$bound_structure$n_fixed
    }/{x$bound_structure$n_assets}"
  )

  cli::cli_text("")

  cli::cli_text("{.strong Asset bounds}")
  cli::cli_text("")

  print_constraint_bounds(
    x$bounds,
    digits = digits
  )

  cli::cli_text("")

  cli::cli_text("{.strong Turnover}")

  if (!x$turnover$enabled) {
    cli::cli_text(
      "  Enabled: no"
    )
  } else {
    cli::cli_text(
      "  Enabled: yes"
    )

    cli::cli_text(
      "  Measure: half L1 distance"
    )

    cli::cli_text(
      "  Limit: {
        format_constraint_number(
          x$turnover$limit,
          digits = digits
        )
      }"
    )

    cli::cli_text(
      "  Minimum required: {
        format_constraint_number(
          x$turnover$minimum_required,
          digits = digits
        )
      }"
    )

    cli::cli_text(
      "  Feasibility headroom: {
        format_constraint_number(
          x$turnover$feasibility_headroom,
          digits = digits
        )
      }"
    )
  }

  invisible(x)
}


