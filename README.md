# conjointGamma

**Fast Bivariate and Trivariate Gamma Random Number Generation via Conjoint Summands**

  `conjointGamma` implements exact, computationally efficient pseudo-random number generators for three-parameter bivariate and trivariate gamma distributions $\mathrm{Gamma}(\alpha_j, \theta_j, \mu_j)$. By decomposing correlated gamma random variables into shared and idiosyncratic gamma components, the package avoids costly numerical inversions of the incomplete gamma function (`qgamma`) while maintaining exact marginal distributions without asymptotic approximation error.

## Key Features

* **Exact Marginal Distributions:** Exploits the closure of the gamma family under convolution, eliminating the marginal approximation error inherent to normal uniform-sum generators.
* **Arithmetic-Optimized Erlang Generators (Method 1):** Collapses sums of standard exponential variates into single logarithms of products of independent uniform variates, requiring at most **3 logarithms** per bivariate pair (`rgamma_biv_erlang`) and **7 logarithms** per trivariate vector (`rgamma_triv_erlang`), with automatic chunking to prevent IEEE 754 floating-point underflow.
* **General Quantile-Free Generators (Method 2):** Supports arbitrary positive shape parameters $\alpha_j > 0$ (`rgamma_biv`, `rgamma_triv`) across the full theoretical correlation feasibility range, delivering speedups of up to **$8\times\text{--}17\times$** over NORTA and copula-based inversion (`qgamma`).
* **Negative Correlation Support:** Implements antithetic shared component coupling $(F_{\alpha_0}^{-1}(U_0), F_{\alpha_0}^{-1}(1 - U_0))$ for $\rho < 0$ while preserving exact right-skewed gamma marginals.
* **Analytical Control over Trivariate Co-Skewness:** Allows users to tune the global shared shape parameter $\alpha_0$ in 3D to control joint third-order tail dependence ($\mu_{1,1,1} = 2\alpha_0$) without altering marginal distributions or pairwise correlations.

## Installation

You can install the development version of `conjointGamma` directly from GitHub using `pak` or `remotes`:

```r
# Option 1: using pak (recommended)
# install.packages("pak")
pak::pak("PiotrSule/conjointGamma")

# Option 2: using remotes
# install.packages("remotes")
remotes::install_github("PiotrSule/conjointGamma")
```

## Quick Start & Examples

### 1. Bivariate Gamma Generation (`rgamma_biv` & `rgamma_biv_erlang`)

```r
library(conjointGamma)
set.seed(2026)

# Method 1: Fast arithmetic generator for integer shapes (Erlang)
# Target correlation: rho = k / sqrt(n1 * n2) = 3 / sqrt(54) = 0.4082
X_erl <- rgamma_biv_erlang(1e5, n1 = 6, n2 = 9, k = 3, theta1 = 2, theta2 = 1, mu1 = 1)
cor(X_erl)

# Method 2: General positive correlation for arbitrary non-integer shapes
X_pos <- rgamma_biv(1e5, alpha1 = 2.5, alpha2 = 7.5, rho = 0.45, theta1 = 1.5, theta2 = 2.0)
cor(X_pos)

# Method 2: Negative correlation via antithetic shared component
X_neg <- rgamma_biv(1e5, alpha1 = 3.0, alpha2 = 5.0, rho = -0.45)
cor(X_neg)
```

### 2. Trivariate Gamma Generation & Co-Skewness Control (`rgamma_triv`)

```r
set.seed(2026)

R <- matrix(c(1.0, 0.5, 0.4,
              0.5, 1.0, 0.6,
              0.4, 0.6, 1.0), nrow = 3, byrow = TRUE)

# Generate 100,000 trivariate gamma vectors (default minimal alpha0)
X_3d <- rgamma_triv(1e5, alphas = c(6, 8, 10), R = R, thetas = c(1.5, 2.0, 0.5))
cor(X_3d)

# Explicitly set global shared parameter alpha0 to increase trivariate co-skewness
# without changing marginals or pairwise correlations
X_3d_high_skew <- rgamma_triv(1e5, alphas = c(6, 8, 10), R = R, alpha0 = 3.0)
cor(X_3d_high_skew)
```

### 3. Solvency II Multi-Line Portfolio Risk Application

```r
set.seed(2026)
N <- 1e6
alphas <- c(4, 6, 3)
thetas <- c(2.5, 3.0, 4.0)

# Fast simulation of 1,000,000 aggregate loss scenarios (L = G1 + G2 + G3)
losses <- rowSums(rgamma_triv_erlang(N, ns = alphas, k_pairs = c(1, 0, 1), k0 = 1, thetas = thetas))
VaR_99 <- quantile(losses, 0.99)
ES_99  <- mean(losses[losses >= VaR_99])

c(VaR_99 = VaR_99, ES_99 = ES_99)
```

## Reference

If you use `conjointGamma` in your research, please cite:

  > Sulewski, P. (2026). *Fast Bivariate and Trivariate Gamma Random Number Generation via Conjoint Summands*. Submitted to *Journal of Statistical Computation and Simulation*.

Based on the conjoint summand paradigm introduced by:

  > Sulewski, P. (2022). Two methods of conjoint summands of generating bivariate and trivariate normal pseudo-random numbers. *Journal of Statistical Computation and Simulation*, 92(8), 1714–1739. https://doi.org

## License

GPL (>= 3)
