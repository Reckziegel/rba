
<!-- README.md is generated from README.Rmd. Please edit that file -->

# rba

<!-- badges: start -->
<!-- badges: end -->

Robust Bayesian Allocation (RBA) is a method pioneered by Attilio
Meucci[^1] in 2011. It ingeniously merges the principles of Robust
Optimization with Bayesian Statistics, offering a comprehensive approach
to portfolio management.

The RBA problem can be articulated as follows:

Maximize: $$ \min_{\mu \in \Theta_{\mu}} w'\mu $$

Subject to the constraint:

$$ \max_{\Sigma \in \Theta_{\Sigma}} w'\Sigma w \leq \sigma $$
$$ w \in \varphi $$

Here, $\varphi$ represents common portfolio constraints, while
$\Theta_{\mu}$ and $\Theta_{\Sigma}$ denote the uncertainty regions for
the location and dispersion parameters, respectively. Essentially,
robust optimization aims to identify the optimal allocation under the
most adverse conditions.

The credibility set for $\mu$, as featured in the objective function, is
defined as:

$$ \Theta_{\mu} = (\mu - \hat{\mu})'S_u^{-1}(\mu - \hat{\mu}) \leq q_u^2 $$

In this equation, $q_u$ specifies the radius within the dispersion
ellipsoid of $\mu$.

Similarly, the feasible set for $\Sigma$, appearing in the constraint,
is expressed as:
$$ \Theta_{\Sigma} = vech(\Sigma - \hat{\Sigma})'S_{\Sigma}^{-1} vech(\Sigma - \hat{\Sigma}) \leq q_{\Sigma}^2 $$

Here, $q_{\Sigma}$ is the radius of the dispersion ellipsoid of
$\Sigma$.

The values for $q_u^2$ and $q_{\Sigma}^2$ are derived from the quantiles
of Chi-Square distributions, with degrees of freedom $N$ and $N(N+1)/2$,
respectively. A confidence level of 5% suggests minimal concern about
estimating errors in $\mu$ and $\Sigma$, whereas a level of 50%
indicates a higher sensitivity to potential estimation inaccuracies.

The Bayesian aspect of RBA is introduced through the concept of
*‘investor experience’*, or the *prior* distribution. This experience is
modeled using a Normal-Inverse Wishart (NIW) distribution:

$$ \mu |\Sigma \sim N \left(\mu_0, \frac{\Sigma}{T_0} \right) $$
$$ \Sigma^{-1} \sim W \left(\nu_0, \frac{\Sigma_0^{-1}}{\nu_0} \right) $$

In these formulas, $\mu_0$ and $\Sigma_0$ represent the parameters
derived from the investor’s experience, while $T_0$ and $\nu_0$ reflect
the investor’s confidence in their initial estimations.

Interestingly, the posterior distribution of these priors also follows a
Normal-Inverse Wishart distribution, with updated parameters:

$$ \mu_1 = \frac{1}{T_1} (T_0 \mu_0 + T \hat{\mu}) $$
$$ \Sigma_1 = \frac{1}{\nu_1} \left( \nu_0 \Sigma_0 + T \hat{\Sigma} + \frac{(\mu_0 - \hat{\mu})(\mu_0 - \hat{\mu})'}{1/T + 1/T_0} \right) $$
$$ T_1 = T_0 + T $$ $$ \nu_1 = \nu_0 + T $$

This characteristic categorizes the NIW as a conjugate distribution,
underlining the elegant integration of robust optimization principles
with Bayesian inference in the RBA approach.

## Installation

You can install the development version of `rba` with the following
command:

``` r
# install.packages("devtools")
devtools::install_github("Reckziegel/rba")
```

## Example

This is a basic example which shows you how to solve a common problem:

``` r
library(rba)
## basic example code
```

[^1]: Reference: Meucci, Attilio. “Robust Bayesian Allocation” (May 12,
    2011). Available at SSRN: <https://ssrn.com/abstract=681553> or
    <http://dx.doi.org/10.2139/ssrn.681553>.
