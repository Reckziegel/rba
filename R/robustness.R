validate_uncertainty_level <- function(level) {
  is_valid <- is.numeric(level) &&
    length(level) == 1L &&
    !is.na(level) &&
    is.finite(level) &&
    level > 0 &&
    level < 1

  if (!is_valid) {
    cli::cli_abort(
      "{.arg level} must be a finite numeric scalar strictly between 0 and 1."
    )
  }

  level
}


compute_mean_uncertainty <- function(
    posterior_mean,
    mean_strength,
    reference_covariance,
    covariance_strength,
    level
) {
  level <- validate_uncertainty_level(
    level
  )

  n_assets <- length(
    posterior_mean
  )

  if (covariance_strength <= n_assets + 1) {
    cli::cli_abort(c(
      "The marginal posterior covariance of {.arg posterior_mean} does not exist.",
      "i" = paste0(
        "Mean uncertainty based on posterior covariance requires ",
        "{.code covariance_strength > n_assets + 1}."
      ),
      "i" = paste0(
        "Received covariance strength {.val {covariance_strength}} ",
        "for {.val {n_assets}} assets."
      )
    ))
  }

  degrees_of_freedom <-
    covariance_strength - n_assets + 1

  dispersion_multiplier <-
    covariance_strength /
    (
      mean_strength *
        (
          covariance_strength -
            n_assets -
            1
        )
    )

  dispersion <-
    dispersion_multiplier * reference_covariance

  radius_squared <-
    n_assets *
    (degrees_of_freedom - 2) /
    degrees_of_freedom *
    stats::qf(
      level,
      df1 = n_assets,
      df2 = degrees_of_freedom
    )

  radius <- sqrt(
    radius_squared
  )

  asset_names <- names(
    posterior_mean
  )

  if (is.null(asset_names)) {
    asset_names <- rownames(
      reference_covariance
    )
  }

  center <- posterior_mean

  if (!is.null(asset_names)) {
    names(center) <- asset_names

    dimnames(dispersion) <- list(
      asset_names,
      asset_names
    )
  }

  list(
    center = center,
    dispersion = dispersion,
    level = level,
    radius = radius,
    radius_squared = radius_squared,
    dimension = n_assets,
    degrees_of_freedom = degrees_of_freedom,
    calibration = "multivariate_t_exact"
  )
}

vech_matrix <- function(x) {
  if (
    !is.matrix(x) ||
    !is.numeric(x) ||
    nrow(x) != ncol(x)
  ) {
    cli::cli_abort(
      "{.arg x} must be a square numeric matrix."
    )
  }

  if (!all(is.finite(x))) {
    cli::cli_abort(
      "{.arg x} must contain only finite values."
    )
  }

  tolerance <- sqrt(.Machine$double.eps) *
    max(
      1,
      max(abs(x))
    )

  if (!isTRUE(all.equal(
    x,
    t(x),
    tolerance = tolerance,
    check.attributes = FALSE
  ))) {
    cli::cli_abort(
      "{.arg x} must be symmetric."
    )
  }

  x[
    lower.tri(
      x,
      diag = TRUE
    )
  ]
}


duplication_matrix <- function(n_assets) {
  is_valid <- is.numeric(n_assets) &&
    length(n_assets) == 1L &&
    !is.na(n_assets) &&
    is.finite(n_assets) &&
    n_assets >= 1 &&
    n_assets <= sqrt(.Machine$integer.max) &&
    n_assets %% 1 == 0

  if (!is_valid) {
    cli::cli_abort(
      "{.arg n_assets} must be a positive whole number."
    )
  }

  n_assets <- as.integer(
    n_assets
  )

  n_unique <- n_assets *
    (n_assets + 1L) /
    2L

  result <- matrix(
    0,
    nrow = n_assets^2,
    ncol = n_unique
  )

  vech_index <- 1L

  for (column_index in seq_len(n_assets)) {
    for (row_index in seq.int(
      column_index,
      n_assets
    )) {
      first_vec_index <-
        row_index +
        (column_index - 1L) *
        n_assets

      result[
        first_vec_index,
        vech_index
      ] <- 1

      if (row_index != column_index) {
        second_vec_index <-
          column_index +
          (row_index - 1L) *
          n_assets

        result[
          second_vec_index,
          vech_index
        ] <- 1
      }

      vech_index <- vech_index + 1L
    }
  }

  result
}

vech_index_pairs <- function(n_assets) {
  mask <- lower.tri(
    matrix(
      0,
      nrow = n_assets,
      ncol = n_assets
    ),
    diag = TRUE
  )

  pairs <- which(
    mask,
    arr.ind = TRUE
  )

  storage.mode(pairs) <- "integer"

  pairs
}


vech_parameter_names <- function(
    asset_names,
    pairs
) {
  if (is.null(asset_names)) {
    return(NULL)
  }

  paste0(
    asset_names[pairs[, "row"]],
    "__",
    asset_names[pairs[, "col"]]
  )
}


compute_vech_dispersion_kernel <- function(
    reference_covariance
) {
  n_assets <- nrow(
    reference_covariance
  )

  pairs <- vech_index_pairs(
    n_assets
  )

  row_index <- pairs[, "row"]
  column_index <- pairs[, "col"]

  first_term <-
    reference_covariance[
      row_index,
      row_index,
      drop = FALSE
    ] *
    reference_covariance[
      column_index,
      column_index,
      drop = FALSE
    ]

  second_term <-
    reference_covariance[
      row_index,
      column_index,
      drop = FALSE
    ] *
    reference_covariance[
      column_index,
      row_index,
      drop = FALSE
    ]

  kernel <- 0.5 * (
    first_term +
      second_term
  )

  asset_names <- rownames(
    reference_covariance
  )

  parameter_names <- vech_parameter_names(
    asset_names = asset_names,
    pairs = pairs
  )

  if (!is.null(parameter_names)) {
    dimnames(kernel) <- list(
      parameter_names,
      parameter_names
    )
  }

  kernel
}


compute_covariance_uncertainty_geometry <- function(
    reference_covariance,
    covariance_strength
) {
  if (
    !is.matrix(reference_covariance) ||
    !is.numeric(reference_covariance) ||
    nrow(reference_covariance) != ncol(reference_covariance)
  ) {
    cli::cli_abort(
      "{.arg reference_covariance} must be a square numeric matrix."
    )
  }

  if (!all(is.finite(reference_covariance))) {
    cli::cli_abort(
      "{.arg reference_covariance} must contain only finite values."
    )
  }

  n_assets <- nrow(
    reference_covariance
  )

  is_valid_strength <-
    is.numeric(covariance_strength) &&
    length(covariance_strength) == 1L &&
    !is.na(covariance_strength) &&
    is.finite(covariance_strength) &&
    covariance_strength > n_assets - 1

  if (!is_valid_strength) {
    cli::cli_abort(c(
      "{.arg covariance_strength} must be greater than {.val {n_assets - 1}}.",
      "i" = paste0(
        "This is the condition for a proper inverse-Wishart ",
        "posterior with {.val {n_assets}} assets."
      )
    ))
  }

  center_multiplier <-
    covariance_strength /
    (
      covariance_strength +
        n_assets +
        1
    )

  center <-
    center_multiplier *
    reference_covariance

  dispersion_multiplier <-
    2 * covariance_strength^2 /
    (
      covariance_strength +
        n_assets +
        1
    )^3

  dispersion_kernel <-
    compute_vech_dispersion_kernel(
      reference_covariance
    )

  dispersion <-
    dispersion_multiplier *
    dispersion_kernel

  n_parameters <-
    n_assets *
    (n_assets + 1L) /
    2L

  list(
    center = center,
    dispersion = dispersion,
    dimension = as.integer(n_parameters),
    parameterization = "vech",
    location = "mode",
    dispersion_type = "modal"
  )
}

validate_uncertainty_dimension <- function(dimension) {
  is_valid <- is.numeric(dimension) &&
    length(dimension) == 1L &&
    !is.na(dimension) &&
    is.finite(dimension) &&
    dimension >= 1 &&
    dimension <= .Machine$integer.max &&
    dimension %% 1 == 0

  if (!is_valid) {
    cli::cli_abort(
      "{.arg dimension} must be a positive whole number."
    )
  }

  as.integer(dimension)
}


calibrate_covariance_uncertainty <- function(
    dimension,
    level
) {
  dimension <- validate_uncertainty_dimension(
    dimension
  )

  level <- validate_uncertainty_level(
    level
  )

  radius_squared <- stats::qchisq(
    level,
    df = dimension
  )

  list(
    level = level,
    radius = sqrt(radius_squared),
    radius_squared = radius_squared,
    calibration = "chi_square_approximation"
  )
}


compute_covariance_uncertainty <- function(
    reference_covariance,
    covariance_strength,
    level
) {
  geometry <- compute_covariance_uncertainty_geometry(
    reference_covariance = reference_covariance,
    covariance_strength = covariance_strength
  )

  calibration <- calibrate_covariance_uncertainty(
    dimension = geometry$dimension,
    level = level
  )

  list(
    center = geometry$center,
    dispersion = geometry$dispersion,
    level = calibration$level,
    radius = calibration$radius,
    radius_squared = calibration$radius_squared,
    dimension = geometry$dimension,
    parameterization = geometry$parameterization,
    location = geometry$location,
    dispersion_type = geometry$dispersion_type,
    calibration = calibration$calibration
  )
}

new_rba_robustness <- function(
    mean,
    covariance,
    posterior,
    metadata
) {
  structure(
    list(
      mean = mean,
      covariance = covariance,
      posterior = posterior,
      metadata = metadata
    ),
    class = "rba_robustness"
  )
}


#' Construct robust Bayesian uncertainty sets
#'
#' Transforms the normal-inverse-Wishart posterior estimated by [rba_fit()]
#' into marginal uncertainty sets for the expected return vector and covariance
#' matrix. These sets provide the statistical uncertainty representation used
#' by subsequent robust allocation problems.
#'
#' @param fit An object of class `rba_fit`, typically returned by [rba_fit()].
#' @param mean_level A numeric scalar strictly between `0` and `1`. Gives the
#'   posterior probability mass contained in the uncertainty ellipsoid for the
#'   mean vector. Defaults to `0.10`.
#' @param covariance_level A numeric scalar strictly between `0` and `1`.
#'   Gives the nominal posterior probability mass used to calibrate the
#'   uncertainty ellipsoid for the covariance matrix. Defaults to `0.10`.
#'
#' @details
#' `rba_robustness()` separates Bayesian estimation from robust decision
#' making.
#'
#' [rba_fit()] describes uncertainty through the posterior distribution of
#' the unknown parameters. `rba_robustness()` transforms that posterior into
#' two marginal location-dispersion ellipsoids:
#'
#' \deqn{
#'   \Theta_\mu
#' }
#'
#' for uncertainty about the expected return vector, and
#'
#' \deqn{
#'   \Theta_\Sigma
#' }
#'
#' for uncertainty about the covariance matrix.
#'
#' No portfolio optimization is performed by this function.
#'
#' The two uncertainty sets are constructed separately rather than from the
#' joint posterior geometry of the mean and precision matrix. This matches the
#' marginal uncertainty representation used in robust Bayesian mean-variance
#' allocation.
#'
#' @section Mean uncertainty:
#'
#' Let the posterior parameters be
#'
#' \deqn{
#'   \mu \mid \Sigma, \mathcal{D}
#'   \sim
#'   N\left(
#'     \mu_1,
#'     \frac{\Sigma}{T_1}
#'   \right)
#' }
#'
#' and
#'
#' \deqn{
#'   \Sigma^{-1} \mid \mathcal{D}
#'   \sim
#'   W_N\left(
#'     \nu_1,
#'     \frac{\Sigma_1^{-1}}{\nu_1}
#'   \right).
#' }
#'
#' The marginal posterior of the mean vector is a multivariate Student
#' distribution with
#'
#' \deqn{
#'   d_\mu = \nu_1 - N + 1
#' }
#'
#' degrees of freedom.
#'
#' The center of the mean uncertainty set is the posterior mean
#'
#' \deqn{
#'   \mu_{\mathrm{ce}} = \mu_1,
#' }
#'
#' and its dispersion matrix is the exact marginal posterior covariance
#'
#' \deqn{
#'   S_\mu
#'   =
#'   \operatorname{Cov}(\mu \mid \mathcal{D})
#'   =
#'   \frac{\nu_1}
#'   {T_1(\nu_1 - N - 1)}
#'   \Sigma_1.
#' }
#'
#' The uncertainty ellipsoid is therefore
#'
#' \deqn{
#'   \Theta_\mu
#'   =
#'   \left\{
#'     \mu :
#'     (\mu-\mu_1)^\prime
#'     S_\mu^{-1}
#'     (\mu-\mu_1)
#'     \leq q_\mu^2
#'   \right\}.
#' }
#'
#' Unlike a normal approximation, the radius is calibrated directly from the
#' exact multivariate Student posterior. For `p = mean_level`,
#'
#' \deqn{
#'   q_\mu^2
#'   =
#'   N
#'   \frac{d_\mu - 2}{d_\mu}
#'   F^{-1}_{N,d_\mu}(p).
#' }
#'
#' Consequently, `mean_level` has an exact posterior-probability
#' interpretation:
#'
#' \deqn{
#'   P(\mu \in \Theta_\mu \mid \mathcal{D}) = \text{mean_level}.
#' }
#'
#' Because this construction uses the marginal covariance of the mean, it
#' requires
#'
#' \deqn{
#'   \nu_1 > N + 1.
#' }
#'
#' A normal-inverse-Wishart posterior may remain proper below this threshold,
#' but `rba_robustness()` cannot construct the complete mean uncertainty set
#' used by this representation when `Cov(mu)` does not exist.
#'
#' @section Covariance uncertainty:
#'
#' The marginal posterior of the covariance matrix is inverse-Wishart. Its
#' uncertainty set is constructed from the mode and the local curvature of
#' the posterior density.
#'
#' The center is the inverse-Wishart mode
#'
#' \deqn{
#'   \Sigma_{\mathrm{ce}}
#'   =
#'   \frac{\nu_1}
#'   {\nu_1 + N + 1}
#'   \Sigma_1.
#' }
#'
#' Because covariance matrices are symmetric, uncertainty is represented in
#' terms of their non-redundant elements using
#' \eqn{\operatorname{vech}(\Sigma)}. The dimension of this parameterization
#' is
#'
#' \deqn{
#'   K = \frac{N(N+1)}{2}.
#' }
#'
#' The modal dispersion is
#'
#' \deqn{
#'   S_\Sigma
#'   =
#'   \frac{2\nu_1^2}
#'   {(\nu_1 + N + 1)^3}
#'   \left[
#'     D_N^\prime
#'     \left(
#'       \Sigma_1^{-1} \otimes \Sigma_1^{-1}
#'     \right)
#'     D_N
#'   \right]^{-1},
#' }
#'
#' where \eqn{D_N} is the duplication matrix and \eqn{\otimes} denotes the
#' Kronecker product.
#'
#' The corresponding uncertainty region is
#'
#' \deqn{
#'   \Theta_\Sigma
#'   =
#'   \left\{
#'     \Sigma \succ 0 :
#'     \operatorname{vech}
#'     (\Sigma-\Sigma_{\mathrm{ce}})^\prime
#'     S_\Sigma^{-1}
#'     \operatorname{vech}
#'     (\Sigma-\Sigma_{\mathrm{ce}})
#'     \leq q_\Sigma^2
#'   \right\}.
#' }
#'
#' The positive-definiteness restriction is part of the mathematical
#' definition of the set: an ellipsoid in `vech` space may otherwise extend
#' outside the cone of admissible covariance matrices.
#'
#' The covariance radius follows the chi-square calibration commonly used in
#' the robust Bayesian allocation construction:
#'
#' \deqn{
#'   q_\Sigma^2
#'   =
#'   \chi^2_K{}^{-1}(p),
#'   \qquad
#'   p = \text{covariance_level}.
#' }
#'
#' This calibration is an approximation rather than an exact probability
#' identity for the inverse-Wishart posterior. For this reason,
#' `covariance_level` should be interpreted as a **nominal posterior mass**,
#' whereas `mean_level` has an exact posterior-probability interpretation.
#'
#' The mode and modal dispersion remain defined under the condition for a
#' proper inverse-Wishart posterior,
#'
#' \deqn{
#'   \nu_1 > N - 1,
#' }
#'
#' even in cases where `E[Sigma | D]` does not exist.
#'
#' @section Difference from Meucci's mean uncertainty formula:
#'
#' The implementation deliberately follows the normal-inverse-Wishart
#' distribution specified by the model rather than reproducing a
#' dimension-independent expression that appears in parts of Meucci's
#' presentation.
#'
#' For a multivariate model with `N` assets, the correct marginal covariance
#' of the posterior mean is
#'
#' \deqn{
#'   \operatorname{Cov}(\mu \mid \mathcal{D})
#'   =
#'   \frac{\nu_1}
#'   {T_1(\nu_1-N-1)}
#'   \Sigma_1,
#' }
#'
#' rather than an expression involving only `nu_1 - 2` in the denominator.
#' The latter coincides with the normal-inverse-Wishart result only in the
#' univariate case.
#'
#' `rba` also calibrates the mean ellipsoid from its exact multivariate
#' Student distribution instead of applying a chi-square approximation.
#'
#' These choices preserve the intended robust Bayesian allocation structure
#' while keeping the statistical layer consistent with the posterior model
#' fitted by [rba_fit()].
#'
#' @section Interpretation:
#'
#' Increasing either uncertainty level increases the corresponding radius and
#' therefore enlarges the uncertainty set.
#'
#' A larger mean uncertainty set allows more adverse expected-return vectors
#' to be considered in a subsequent robust optimization problem. A larger
#' covariance uncertainty set similarly allows a wider range of covariance
#' matrices around the inverse-Wishart mode.
#'
#' `rba_robustness()` itself does not select worst-case parameters or portfolio
#' weights. It only constructs the statistical uncertainty sets required for
#' those later decisions.
#'
#' @return
#' An object of class `rba_robustness` containing:
#'
#' \describe{
#'   \item{`mean`}{
#'     Mean uncertainty specification containing the posterior center,
#'     dispersion matrix, requested posterior level, radius, squared radius,
#'     dimension, Student degrees of freedom, and calibration method.
#'   }
#'   \item{`covariance`}{
#'     Covariance uncertainty specification containing the inverse-Wishart
#'     mode, modal dispersion in `vech` coordinates, nominal posterior level,
#'     radius, squared radius, dimension, parameterization, and calibration
#'     method.
#'   }
#'   \item{`posterior`}{
#'     Posterior strengths used to construct the uncertainty sets.
#'   }
#'   \item{`metadata`}{
#'     Metadata describing the number of assets, posterior distribution, and
#'     marginal uncertainty representation.
#'   }
#' }
#'
#' @seealso
#' [rba_fit()], [rba_posterior_draws()], [rba_diagnostics()]
#'
#' @examples
#' asset_names <- c(
#'   "asset_a",
#'   "asset_b"
#' )
#'
#' returns <- matrix(
#'   c(
#'     0.01,  0.02,
#'    -0.02,  0.01,
#'     0.03, -0.01,
#'     0.02,  0.04,
#'    -0.01,  0.02,
#'     0.04,  0.03
#'   ),
#'   ncol = 2,
#'   byrow = TRUE,
#'   dimnames = list(
#'     NULL,
#'     asset_names
#'   )
#' )
#'
#' prior_covariance <- matrix(
#'   c(
#'     0.04, 0.01,
#'     0.01, 0.05
#'   ),
#'   nrow = 2,
#'   dimnames = list(
#'     asset_names,
#'     asset_names
#'   )
#' )
#'
#' prior <- rba_prior(
#'   mean = stats::setNames(
#'     c(0.01, 0.02),
#'     asset_names
#'   ),
#'   covariance = prior_covariance,
#'   mean_weight = 0.5,
#'   covariance_weight = 0.5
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
#' robustness
#'
#' summary(robustness)
#'
#' robustness$mean$center
#' robustness$mean$radius
#'
#' robustness$covariance$center
#' robustness$covariance$radius
#'
#' @export
rba_robustness <- function(fit, mean_level = 0.10, covariance_level = 0.10) {

  if (!inherits(fit, "rba_fit")) {
    cli::cli_abort(
      "{.arg fit} must be an {.cls rba_fit} object."
    )
  }

  posterior_mean <- fit$posterior$mean
  mean_strength <- fit$posterior$mean_strength
  reference_covariance <- fit$posterior$covariance
  covariance_strength <- fit$posterior$covariance_strength

  mean_uncertainty <- compute_mean_uncertainty(
    posterior_mean = posterior_mean,
    mean_strength = mean_strength,
    reference_covariance = reference_covariance,
    covariance_strength = covariance_strength,
    level = mean_level
  )

  covariance_uncertainty <- compute_covariance_uncertainty(
    reference_covariance = reference_covariance,
    covariance_strength = covariance_strength,
    level = covariance_level
  )

  posterior <- list(
    mean_strength = mean_strength,
    covariance_strength = covariance_strength
  )

  metadata <- list(
    n_assets = length(posterior_mean),
    representation = "marginal",
    distribution = "normal_inverse_wishart"
  )

  new_rba_robustness(
    mean = mean_uncertainty,
    covariance = covariance_uncertainty,
    posterior = posterior,
    metadata = metadata
  )
}

format_posterior_mass <- function(x) {
  paste0(
    formatC(
      100 * x,
      format = "f",
      digits = 1L
    ),
    "%"
  )
}


format_robustness_calibration <- function(x) {
  switch(
    x,
    multivariate_t_exact = "exact multivariate Student t",
    chi_square_approximation = "chi-square approximation",
    x
  )
}


#' @export
print.rba_robustness <- function(
    x,
    ...
) {
  mean_uncertainty <- x$mean
  covariance_uncertainty <- x$covariance

  mean_mass <- format_posterior_mass(
    mean_uncertainty$level
  )

  covariance_mass <- format_posterior_mass(
    covariance_uncertainty$level
  )

  mean_calibration <- format_robustness_calibration(
    mean_uncertainty$calibration
  )

  covariance_calibration <- format_robustness_calibration(
    covariance_uncertainty$calibration
  )

  cli::cli_text(
    "{.cls rba_robustness}"
  )

  cli::cli_text("")

  cli::cli_text(
    "Assets:          {x$metadata$n_assets}"
  )

  cli::cli_text(
    "Representation:  {x$metadata$representation}"
  )

  cli::cli_text("")

  cli::cli_text(
    "{.strong Mean uncertainty}"
  )

  cli::cli_text(
    "  Posterior mass:  {mean_mass}"
  )

  cli::cli_text(
    "  Dimension:       {mean_uncertainty$dimension}"
  )

  cli::cli_text(
    "  Center:          posterior mean"
  )

  cli::cli_text(
    "  Calibration:     {mean_calibration}"
  )

  cli::cli_text("")

  cli::cli_text(
    "{.strong Covariance uncertainty}"
  )

  cli::cli_text(
    "  Nominal posterior mass:  {covariance_mass}"
  )

  cli::cli_text(
    "  Dimension:               {covariance_uncertainty$dimension} (vech)"
  )

  cli::cli_text(
    "  Center:                  inverse-Wishart mode"
  )

  cli::cli_text(
    "  Calibration:             {covariance_calibration}"
  )

  invisible(x)
}

new_summary_rba_robustness <- function(
    posterior,
    mean,
    covariance,
    metadata
) {
  structure(
    list(
      posterior = posterior,
      mean = mean,
      covariance = covariance,
      metadata = metadata
    ),
    class = "summary_rba_robustness"
  )
}


#' @export
summary.rba_robustness <- function(
    object,
    ...
) {
  posterior <- list(
    mean_strength = object$posterior$mean_strength,
    covariance_strength = object$posterior$covariance_strength
  )

  mean <- list(
    level = object$mean$level,
    radius = object$mean$radius,
    radius_squared = object$mean$radius_squared,
    dimension = object$mean$dimension,
    degrees_of_freedom = object$mean$degrees_of_freedom,
    center = "posterior_mean",
    dispersion = "posterior_covariance",
    calibration = object$mean$calibration
  )

  covariance <- list(
    level = object$covariance$level,
    radius = object$covariance$radius,
    radius_squared = object$covariance$radius_squared,
    dimension = object$covariance$dimension,
    parameterization = object$covariance$parameterization,
    center = object$covariance$location,
    dispersion = object$covariance$dispersion_type,
    calibration = object$covariance$calibration
  )

  metadata <- object$metadata

  new_summary_rba_robustness(
    posterior = posterior,
    mean = mean,
    covariance = covariance,
    metadata = metadata
  )
}


format_robustness_number <- function(x) {
  format(
    signif(x, digits = 6L),
    trim = TRUE,
    scientific = FALSE
  )
}


#' @export
print.summary_rba_robustness <- function(
    x,
    ...
) {
  mean_mass <- format_posterior_mass(
    x$mean$level
  )

  covariance_mass <- format_posterior_mass(
    x$covariance$level
  )

  mean_radius <- format_robustness_number(
    x$mean$radius
  )

  mean_radius_squared <- format_robustness_number(
    x$mean$radius_squared
  )

  covariance_radius <- format_robustness_number(
    x$covariance$radius
  )

  covariance_radius_squared <- format_robustness_number(
    x$covariance$radius_squared
  )

  mean_strength <- format_robustness_number(
    x$posterior$mean_strength
  )

  covariance_strength <- format_robustness_number(
    x$posterior$covariance_strength
  )

  mean_calibration <- format_robustness_calibration(
    x$mean$calibration
  )

  covariance_calibration <- format_robustness_calibration(
    x$covariance$calibration
  )

  cli::cli_text(
    "{.cls summary_rba_robustness}"
  )

  cli::cli_text("")

  cli::cli_text(
    "{.strong Posterior}"
  )

  cli::cli_text(
    "  Assets:               {x$metadata$n_assets}"
  )

  cli::cli_text(
    "  Representation:       {x$metadata$representation}"
  )

  cli::cli_text(
    "  Mean strength:        {mean_strength}"
  )

  cli::cli_text(
    "  Covariance strength:  {covariance_strength}"
  )

  cli::cli_text("")

  cli::cli_text(
    "{.strong Mean uncertainty}"
  )

  cli::cli_text(
    "  Posterior mass:      {mean_mass}"
  )

  cli::cli_text(
    "  Dimension:           {x$mean$dimension}"
  )

  cli::cli_text(
    "  Student t df:        {x$mean$degrees_of_freedom}"
  )

  cli::cli_text(
    "  Radius:              {mean_radius}"
  )

  cli::cli_text(
    "  Radius squared:      {mean_radius_squared}"
  )

  cli::cli_text(
    "  Center:              posterior mean"
  )

  cli::cli_text(
    "  Dispersion:          posterior covariance of mean"
  )

  cli::cli_text(
    "  Calibration:         {mean_calibration}"
  )

  cli::cli_text("")

  cli::cli_text(
    "{.strong Covariance uncertainty}"
  )

  cli::cli_text(
    "  Nominal posterior mass:  {covariance_mass}"
  )

  cli::cli_text(
    "  Dimension:               {x$covariance$dimension}"
  )

  cli::cli_text(
    "  Parameterization:        vech"
  )

  cli::cli_text(
    "  Radius:                  {covariance_radius}"
  )

  cli::cli_text(
    "  Radius squared:          {covariance_radius_squared}"
  )

  cli::cli_text(
    "  Center:                  inverse-Wishart mode"
  )

  cli::cli_text(
    "  Dispersion:              modal"
  )

  cli::cli_text(
    "  Calibration:             {covariance_calibration}"
  )

  cli::cli_text("")

  cli::cli_text(
    "{.emph Note:} covariance posterior mass is nominal because its ",
    "chi-square calibration is approximate."
  )

  invisible(x)
}
