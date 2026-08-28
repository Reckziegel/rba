validate_worst_case_weights <- function(robustness, weights) {

  if (!inherits(robustness, "rba_robustness")) {
    cli::cli_abort(
      "{.arg robustness} must be an {.cls rba_robustness} object."
    )
  }

  if (!is.numeric(weights) || !is.null(dim(weights))) {
    cli::cli_abort(
      "{.arg weights} must be a numeric vector."
    )
  }

  n_assets <- robustness$metadata$n_assets
  asset_names <- names(robustness$mean$center)

  if (length(weights) != n_assets) {
    cli::cli_abort(
      c(
        "{.arg weights} must have length {n_assets}.",
        "x" = "It has length {length(weights)}."
      )
    )
  }

  if (any(!is.finite(weights))) {
    cli::cli_abort(
      "{.arg weights} must contain only finite values."
    )
  }

  weight_names <- names(weights)

  if (!is.null(weight_names)) {
    if (is.null(asset_names)) {
      cli::cli_abort(
        c(
          "Named {.arg weights} cannot be matched to the robustness object.",
          "x" = "The robustness object does not contain asset names."
        )
      )
    }

    if (!identical(weight_names, asset_names)) {
      cli::cli_abort(
        c(
          "Names of {.arg weights} must match the asset names exactly.",
          "i" = "Asset order is part of the contract and is not reordered."
        )
      )
    }
  } else if (!is.null(asset_names)) {
    names(weights) <- asset_names
  }

  weights
}


quadratic_form <- function(x, matrix) {
  drop(crossprod(x, matrix %*% x))
}


compute_worst_case_mean <- function(robustness, weights) {
  center <- robustness$mean$center
  dispersion <- robustness$mean$dispersion
  radius <- robustness$mean$radius

  center_value <- sum(weights * center)

  if (all(weights == 0)) {
    return(
      list(
        center_value = 0,
        penalty = 0,
        worst_case_value = 0,
        worst_case_parameter = center,
        optimizer_unique = FALSE
      )
    )
  }

  directional_dispersion <- quadratic_form(weights, dispersion)

  directional_scale <- sqrt(directional_dispersion)
  penalty <- radius * directional_scale
  adversarial_direction <- drop(dispersion %*% weights)
  names(adversarial_direction) <- names(center)

  worst_case_parameter <- center - radius * adversarial_direction / directional_scale

  list(
    center_value = center_value,
    penalty = penalty,
    worst_case_value = center_value - penalty,
    worst_case_parameter = worst_case_parameter,
    optimizer_unique = TRUE
  )
}


compute_worst_case_covariance <- function(robustness, weights) {

  center <- robustness$covariance$center
  radius <- robustness$covariance$radius

  n_assets <- robustness$metadata$n_assets
  covariance_strength <- robustness$posterior$covariance_strength

  center_value <- quadratic_form(weights, center)

  if (all(weights == 0)) {
    return(
      list(
        center_value = 0,
        penalty = 0,
        worst_case_value = 0,
        worst_case_parameter = center,
        optimizer_unique = FALSE
      )
    )
  }

  relative_penalty <- radius * sqrt(2 / (covariance_strength + n_assets + 1))
  center_direction <- drop(center %*% weights)
  names(center_direction) <- rownames(center)

  adversarial_update <- relative_penalty * tcrossprod(center_direction) / center_value
  dimnames(adversarial_update) <- dimnames(center)

  worst_case_parameter <- center + adversarial_update
  penalty <- relative_penalty * center_value

  list(
    center_value = center_value,
    penalty = penalty,
    worst_case_value = center_value + penalty,
    worst_case_parameter = worst_case_parameter,
    optimizer_unique = TRUE
  )
}


new_rba_worst_case <- function(
    weights,
    mean,
    covariance,
    metadata
) {
  structure(
    list(
      weights = weights,
      mean = mean,
      covariance = covariance,
      metadata = metadata
    ),
    class = "rba_worst_case"
  )
}


#' Worst-case parameters for a fixed portfolio
#'
#' Evaluates the worst-case expected return and portfolio variance implied by
#' the marginal uncertainty sets constructed by [rba_robustness()] for a fixed
#' vector of portfolio weights.
#'
#' `rba_worst_case()` is an analytical evaluation layer. It does not optimize
#' portfolio weights, enforce investment constraints, or choose an allocation.
#' Instead, it answers the following questions for a given portfolio
#' \eqn{w}:
#'
#' \deqn{
#'   \min_{\mu \in \Theta_\mu} w^\top \mu
#' }
#'
#' and
#'
#' \deqn{
#'   \max_{\Sigma \in \Theta_\Sigma} w^\top \Sigma w.
#' }
#'
#' These problems connect posterior parameter uncertainty to robust portfolio
#' evaluation while remaining separate from the subsequent constraint and
#' optimization layers.
#'
#' @section Worst-case expected return:
#'
#' Let the marginal mean uncertainty set be
#'
#' \deqn{
#'   \Theta_\mu =
#'   \left\{
#'     \mu :
#'     (\mu - c_\mu)^\top
#'     S_\mu^{-1}
#'     (\mu - c_\mu)
#'     \leq q_\mu^2
#'   \right\},
#' }
#'
#' where \eqn{c_\mu} is the posterior location, \eqn{S_\mu} is its
#' dispersion matrix, and \eqn{q_\mu} is the radius returned by
#' [rba_robustness()].
#'
#' For any nonzero portfolio \eqn{w}, the worst-case expected return is
#'
#' \deqn{
#'   w^\top c_\mu
#'   -
#'   q_\mu
#'   \sqrt{w^\top S_\mu w}.
#' }
#'
#' The corresponding adversarial expected-return vector is
#'
#' \deqn{
#'   \mu_{\mathrm{wc}}(w)
#'   =
#'   c_\mu
#'   -
#'   q_\mu
#'   \frac{S_\mu w}
#'        {\sqrt{w^\top S_\mu w}}.
#' }
#'
#' Under the normal-inverse-Wishart posterior used by `rba`,
#'
#' \deqn{
#'   S_\mu
#'   =
#'   \frac{\nu_1}
#'        {T_1(\nu_1 - N - 1)}
#'   \Sigma_1,
#' }
#'
#' and therefore
#'
#' \deqn{
#'   w^\top \mu_{\mathrm{wc}}
#'   =
#'   w^\top \mu_1
#'   -
#'   \gamma_\mu
#'   \sqrt{w^\top \Sigma_1 w},
#' }
#'
#' where
#'
#' \deqn{
#'   \gamma_\mu
#'   =
#'   q_\mu
#'   \sqrt{
#'     \frac{\nu_1}
#'          {T_1(\nu_1 - N - 1)}
#'   }.
#' }
#'
#' Thus the robust adjustment has a direct economic decomposition:
#'
#' \deqn{
#'   \text{posterior expected return}
#'   -
#'   \text{mean uncertainty penalty}
#'   =
#'   \text{worst-case expected return}.
#' }
#'
#' @section Worst-case covariance:
#'
#' Let
#'
#' \deqn{
#'   C_\Sigma
#'   =
#'   \frac{\nu_1}
#'        {\nu_1 + N + 1}
#'   \Sigma_1
#' }
#'
#' denote the inverse-Wishart mode used as the center of the covariance
#' uncertainty set.
#'
#' For a nonzero portfolio, define
#'
#' \deqn{
#'   \kappa_\Sigma
#'   =
#'   q_\Sigma
#'   \sqrt{
#'     \frac{2}
#'          {\nu_1 + N + 1}
#'   }.
#' }
#'
#' The covariance matrix that maximizes portfolio variance over the
#' location-dispersion ellipsoid is
#'
#' \deqn{
#'   \Sigma_{\mathrm{wc}}(w)
#'   =
#'   C_\Sigma
#'   +
#'   \kappa_\Sigma
#'   \frac{
#'     (C_\Sigma w)(C_\Sigma w)^\top
#'   }{
#'     w^\top C_\Sigma w
#'   }.
#' }
#'
#' Consequently,
#'
#' \deqn{
#'   w^\top
#'   \Sigma_{\mathrm{wc}}
#'   w
#'   =
#'   (1 + \kappa_\Sigma)
#'   w^\top C_\Sigma w.
#' }
#'
#' This yields the decomposition
#'
#' \deqn{
#'   \text{central variance}
#'   +
#'   \text{covariance uncertainty penalty}
#'   =
#'   \text{worst-case variance}.
#' }
#'
#' Notice that the optimized quantity is portfolio **variance**,
#' \eqn{w^\top \Sigma w}, rather than volatility. The function therefore
#' reports variance throughout its public interface.
#'
#' @section Positive definiteness:
#'
#' The full location-dispersion ellipsoid for
#' \eqn{\operatorname{vech}(\Sigma)} may extend outside the cone of
#' positive-definite matrices for sufficiently large radii.
#'
#' This does not affect the closed-form adversary relevant for a fixed
#' portfolio. The covariance update can be written as
#'
#' \deqn{
#'   \Sigma_{\mathrm{wc}}
#'   =
#'   C_\Sigma
#'   +
#'   b
#'   (C_\Sigma w)(C_\Sigma w)^\top,
#' }
#'
#' with \eqn{b \geq 0}. Since \eqn{C_\Sigma} is positive definite and the
#' second term is positive semidefinite,
#'
#' \deqn{
#'   \Sigma_{\mathrm{wc}} \succ 0.
#' }
#'
#' Therefore the unconstrained maximizer over the covariance ellipsoid is
#' already inside the positive-definite cone, and explicitly imposing
#' positive definiteness does not change this worst-case solution.
#'
#' @section Boundary solutions:
#'
#' For nonzero `weights`, both adversarial parameters lie on the boundaries
#' of their respective uncertainty sets.
#'
#' For the mean,
#'
#' \deqn{
#'   (\mu_{\mathrm{wc}} - c_\mu)^\top
#'   S_\mu^{-1}
#'   (\mu_{\mathrm{wc}} - c_\mu)
#'   =
#'   q_\mu^2.
#' }
#'
#' For covariance,
#'
#' \deqn{
#'   \operatorname{vech}
#'   (\Sigma_{\mathrm{wc}} - C_\Sigma)^\top
#'   S_\Sigma^{-1}
#'   \operatorname{vech}
#'   (\Sigma_{\mathrm{wc}} - C_\Sigma)
#'   =
#'   q_\Sigma^2.
#' }
#'
#' @section Zero portfolio:
#'
#' When all portfolio weights are exactly zero, both objectives are
#' identically zero:
#'
#' \deqn{
#'   w^\top \mu = 0
#' }
#'
#' and
#'
#' \deqn{
#'   w^\top \Sigma w = 0.
#' }
#'
#' In this case the worst-case parameters are not unique. `rba` uses the
#' uncertainty-set centers as canonical representatives:
#'
#' \deqn{
#'   \mu_{\mathrm{wc}} = c_\mu,
#'   \qquad
#'   \Sigma_{\mathrm{wc}} = C_\Sigma.
#' }
#'
#' The returned object records this explicitly through
#' `optimizer_unique = FALSE`.
#'
#' No numerical tolerance is used to classify a portfolio as zero.
#'
#' @section Weight scaling:
#'
#' The function places no budget, long-only, or leverage restrictions on
#' `weights`.
#'
#' For any positive scalar \eqn{a},
#'
#' \deqn{
#'   \mu_{\mathrm{wc}}(aw)
#'   =
#'   \mu_{\mathrm{wc}}(w).
#' }
#'
#' For negative scaling, the worst-case mean moves to the opposite boundary
#' point because the direction of the linear objective changes sign.
#'
#' The covariance adversary is invariant to any nonzero scalar:
#'
#' \deqn{
#'   \Sigma_{\mathrm{wc}}(aw)
#'   =
#'   \Sigma_{\mathrm{wc}}(w),
#'   \qquad a \neq 0.
#' }
#'
#' Its worst-case variance scales quadratically with portfolio size.
#'
#' @section Asset names and ordering:
#'
#' Asset order is part of the public contract.
#'
#' If `weights` is named, its names and their order must match the asset names
#' stored in `robustness` exactly. Named weights are never silently reordered.
#'
#' If `weights` is unnamed, the asset ordering from `robustness` is assumed
#' and those names are propagated to the internal copy of the weight vector.
#'
#' Simultaneously permuting the uncertainty-set parameters and portfolio
#' weights leaves the worst-case objective values unchanged and permutes the
#' adversarial parameters accordingly.
#'
#' @section Posterior calibration:
#'
#' `rba_worst_case()` inherits the uncertainty levels and calibration methods
#' from [rba_robustness()].
#'
#' Mean uncertainty uses the exact multivariate Student-\eqn{t} calibration
#' adopted by `rba`, so `mean_level` has an exact posterior-mass
#' interpretation under the assumed model.
#'
#' Covariance uncertainty currently uses a chi-square approximation, so
#' `covariance_level` represents nominal rather than exact posterior mass.
#' `rba_worst_case()` preserves this distinction in its metadata and summary
#' output.
#'
#' @section No portfolio constraints:
#'
#' `rba_worst_case()` evaluates a mathematical portfolio direction; it does
#' not determine whether the portfolio is economically admissible.
#'
#' Consequently, weights:
#'
#' * do not need to sum to one;
#' * may be negative;
#' * may represent leveraged portfolios.
#'
#' Investment admissibility belongs to the separate constraint layer of the
#' package.
#'
#' @param robustness An object of class `rba_robustness`, typically produced
#'   by [rba_robustness()].
#' @param weights A numeric vector of finite portfolio weights with one entry
#'   per asset. If named, names and order must match `robustness` exactly.
#'
#' @return
#' An object of class `rba_worst_case` with components:
#'
#' * `weights`: the validated portfolio weights, with asset names propagated
#'   when available;
#' * `mean`: worst-case expected-return information, including the central
#'   value, uncertainty penalty, worst-case value, adversarial mean vector,
#'   and optimizer uniqueness;
#' * `covariance`: worst-case variance information, including the central
#'   value, uncertainty penalty, worst-case value, adversarial covariance
#'   matrix, and optimizer uniqueness;
#' * `metadata`: information about dimensions, uncertainty levels,
#'   calibration methods, representation, solution method, and whether the
#'   portfolio is identically zero.
#'
#' @details
#' Both optimization problems have closed-form solutions. No numerical solver
#' is used by `rba_worst_case()`.
#'
#' The closed forms are evaluated directly from the uncertainty-set
#' representation stored in `robustness`. The function does not reconstruct
#' or invert the original posterior matrices when those operations are not
#' required.
#'
#' The analytical solutions are also useful as a reference for later robust
#' portfolio optimization: any future solver should reproduce these
#' worst-case evaluations for a fixed portfolio.
#'
#' @examples
#' asset_names <- c("asset_a", "asset_b")
#'
#' returns <- matrix(
#'   c(
#'     -0.02,  0.01,
#'      0.01, -0.01,
#'      0.03,  0.02,
#'     -0.01,  0.00,
#'      0.02,  0.01,
#'      0.00, -0.02
#'   ),
#'   ncol = 2,
#'   byrow = TRUE,
#'   dimnames = list(
#'     NULL,
#'     asset_names
#'   )
#' )
#'
#' prior_covariance <- diag(
#'   c(0.02, 0.03)
#' )
#'
#' dimnames(prior_covariance) <- list(
#'   asset_names,
#'   asset_names
#' )
#'
#' prior <- rba_prior(
#'   mean = stats::setNames(
#'     c(0, 0),
#'     asset_names
#'   ),
#'   covariance = prior_covariance,
#'   mean_weight = 0.50,
#'   covariance_weight = 0.50
#' )
#'
#' fit <- rba_fit(
#'   returns = returns,
#'   prior = prior
#' )
#'
#' robustness <- rba_robustness(
#'   fit,
#'   mean_level = 0.10,
#'   covariance_level = 0.10
#' )
#'
#' worst_case <- rba_worst_case(
#'   robustness,
#'   weights = c(
#'     asset_a = 0.40,
#'     asset_b = 0.60
#'   )
#' )
#'
#' worst_case
#' summary(worst_case)
#'
#' worst_case$mean$worst_case_parameter
#' worst_case$covariance$worst_case_parameter
#'
#' @seealso
#' [rba_robustness()], [rba_fit()]
#'
#' @export
rba_worst_case <- function(robustness, weights) {

  weights <- validate_worst_case_weights(
    robustness,
    weights
  )

  mean <- compute_worst_case_mean(
    robustness,
    weights
  )

  covariance <- compute_worst_case_covariance(
    robustness,
    weights
  )

  metadata <- list(
    n_assets = robustness$metadata$n_assets,
    representation = robustness$metadata$representation,
    method = "closed_form",
    mean_level = robustness$mean$level,
    covariance_level = robustness$covariance$level,
    mean_calibration = robustness$mean$calibration,
    covariance_calibration = robustness$covariance$calibration,
    zero_weights = all(weights == 0)
  )

  new_rba_worst_case(
    weights = weights,
    mean = mean,
    covariance = covariance,
    metadata = metadata
  )
}

format_worst_case_number <- function(x) {
  trimws(
    formatC(
      x,
      digits = 6,
      format = "g"
    )
  )
}


format_worst_case_percent <- function(x) {
  sprintf(
    "%.1f%%",
    100 * x
  )
}


format_worst_case_calibration <- function(x) {
  labels <- c(
    multivariate_t_exact = "exact multivariate Student t",
    chi_square_approximation = "chi-square approximation"
  )

  if (x %in% names(labels)) {
    return(
      unname(labels[[x]])
    )
  }

  gsub(
    "_",
    " ",
    x,
    fixed = TRUE
  )
}


#' @export
print.rba_worst_case <- function(x, ...) {
  cli::cli_text("{.cls rba_worst_case}")
  cli::cli_text("")

  cli::cli_text(
    "{.field Assets:} {x$metadata$n_assets}"
  )

  cli::cli_text(
    "{.field Method:} closed form"
  )

  cli::cli_text("")

  cli::cli_text(
    "{.strong Mean uncertainty}"
  )

  cli::cli_text(
    "  Center expected return:     {
      format_worst_case_number(x$mean$center_value)
    }"
  )

  cli::cli_text(
    "  Uncertainty penalty:        {
      format_worst_case_number(x$mean$penalty)
    }"
  )

  cli::cli_text(
    "  Worst-case expected return: {
      format_worst_case_number(x$mean$worst_case_value)
    }"
  )

  cli::cli_text("")

  cli::cli_text(
    "{.strong Covariance uncertainty}"
  )

  cli::cli_text(
    "  Center variance:             {
      format_worst_case_number(x$covariance$center_value)
    }"
  )

  cli::cli_text(
    "  Uncertainty penalty:         {
      format_worst_case_number(x$covariance$penalty)
    }"
  )

  cli::cli_text(
    "  Worst-case variance:         {
      format_worst_case_number(x$covariance$worst_case_value)
    }"
  )

  if (isTRUE(x$metadata$zero_weights)) {
    cli::cli_text("")

    cli::cli_alert_info(
      paste(
        "Worst-case parameters are not unique for zero weights;",
        "the uncertainty-set centers are returned."
      )
    )
  }

  invisible(x)
}


#' @export
summary.rba_worst_case <- function(object, ...) {
  portfolio <- list(
    n_assets = length(object$weights),
    net_exposure = sum(object$weights),
    gross_exposure = sum(abs(object$weights)),
    n_long = sum(object$weights > 0),
    n_short = sum(object$weights < 0),
    n_zero = sum(object$weights == 0)
  )

  mean <- list(
    level = object$metadata$mean_level,
    calibration = object$metadata$mean_calibration,
    center_value = object$mean$center_value,
    penalty = object$mean$penalty,
    worst_case_value = object$mean$worst_case_value,
    optimizer_unique = object$mean$optimizer_unique
  )

  covariance <- list(
    level = object$metadata$covariance_level,
    calibration = object$metadata$covariance_calibration,
    center_value = object$covariance$center_value,
    penalty = object$covariance$penalty,
    worst_case_value = object$covariance$worst_case_value,
    optimizer_unique = object$covariance$optimizer_unique
  )

  metadata <- list(
    representation = object$metadata$representation,
    method = object$metadata$method,
    zero_weights = object$metadata$zero_weights
  )

  structure(
    list(
      portfolio = portfolio,
      mean = mean,
      covariance = covariance,
      metadata = metadata
    ),
    class = "summary_rba_worst_case"
  )
}


#' @export
print.summary_rba_worst_case <- function(x, ...) {
  cli::cli_text("{.cls summary_rba_worst_case}")
  cli::cli_text("")

  cli::cli_text(
    "{.strong Portfolio}"
  )

  cli::cli_text(
    "  Assets:          {x$portfolio$n_assets}"
  )

  cli::cli_text(
    "  Net exposure:    {
      format_worst_case_number(x$portfolio$net_exposure)
    }"
  )

  cli::cli_text(
    "  Gross exposure:  {
      format_worst_case_number(x$portfolio$gross_exposure)
    }"
  )

  cli::cli_text(
    "  Long positions:  {x$portfolio$n_long}"
  )

  cli::cli_text(
    "  Short positions: {x$portfolio$n_short}"
  )

  cli::cli_text(
    "  Zero positions:  {x$portfolio$n_zero}"
  )

  cli::cli_text("")

  cli::cli_text(
    "{.strong Mean uncertainty}"
  )

  cli::cli_text(
    "  Posterior mass:             {
      format_worst_case_percent(x$mean$level)
    }"
  )

  cli::cli_text(
    "  Calibration:                {
      format_worst_case_calibration(x$mean$calibration)
    }"
  )

  cli::cli_text(
    "  Center expected return:     {
      format_worst_case_number(x$mean$center_value)
    }"
  )

  cli::cli_text(
    "  Uncertainty penalty:        {
      format_worst_case_number(x$mean$penalty)
    }"
  )

  cli::cli_text(
    "  Worst-case expected return: {
      format_worst_case_number(x$mean$worst_case_value)
    }"
  )

  cli::cli_text(
    "  Optimizer unique:           {
      if (x$mean$optimizer_unique) 'yes' else 'no'
    }"
  )

  cli::cli_text("")

  cli::cli_text(
    "{.strong Covariance uncertainty}"
  )

  cli::cli_text(
    "  Nominal posterior mass: {
      format_worst_case_percent(x$covariance$level)
    }"
  )

  cli::cli_text(
    "  Calibration:            {
      format_worst_case_calibration(x$covariance$calibration)
    }"
  )

  cli::cli_text(
    "  Center variance:         {
      format_worst_case_number(x$covariance$center_value)
    }"
  )

  cli::cli_text(
    "  Uncertainty penalty:     {
      format_worst_case_number(x$covariance$penalty)
    }"
  )

  cli::cli_text(
    "  Worst-case variance:     {
      format_worst_case_number(x$covariance$worst_case_value)
    }"
  )

  cli::cli_text(
    "  Optimizer unique:        {
      if (x$covariance$optimizer_unique) 'yes' else 'no'
    }"
  )

  if (isTRUE(x$metadata$zero_weights)) {
    cli::cli_text("")

    cli::cli_alert_info(
      paste(
        "The zero portfolio has non-unique worst-case parameters;",
        "the uncertainty-set centers are used as canonical optimizers."
      )
    )
  }

  invisible(x)
}
