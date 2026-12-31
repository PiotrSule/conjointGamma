#' Fast Sum of Standard Exponential Variates via Logarithmic Product Identity
#'
#' Computes \eqn{-\ln(\prod_{i=1}^m U_i)} using vectorized multiplication and
#' automatic chunking to prevent IEEE 754 floating-point underflow when \code{m > 500}.
#'
#' @param N Positive integer; number of random draws.
#' @param m Non-negative integer; number of standard exponential summands.
#' @param chunk_size Positive integer; maximum number of uniform factors multiplied
#'   before taking the logarithm (default \code{500L}).
#'
#' @return A numeric vector of length \code{N} distributed as \code{Gamma(m, 1)}.
#' @keywords internal
.sum_exp_fast <- function(N, m, chunk_size = 500L) {
  if (m == 0L) return(numeric(N))
  if (m == 1L) return(-log(stats::runif(N)))

  res <- numeric(N)
  rem <- m
  while (rem > 0L) {
    step <- min(rem, chunk_size)
    p <- stats::runif(N)
    if (step > 1L) {
      for (j in 2:step) {
        p <- p * stats::runif(N)
      }
    }
    res <- res - log(p)
    rem <- rem - step
  }
  res
}

#' Antithetic Covariance of a Standard Gamma Random Variable
#'
#' Evaluates \eqn{\mathrm{Cov}(F_{\alpha_0}^{-1}(U), F_{\alpha_0}^{-1}(1 - U))}
#' via midpoint quadrature on \eqn{(0, 1)}.
#'
#' @param a0 Non-negative numeric; shared shape parameter \eqn{\alpha_0}.
#' @param n_grid Positive integer; number of quadrature grid points (default \code{10000L}).
#'
#' @return Numeric scalar representing the countermonotonic covariance.
#' @keywords internal
.antithetic_gamma_cov <- function(a0, n_grid = 10000L) {
  if (a0 <= 0) return(0)
  u <- ((1:n_grid) - 0.5) / n_grid
  q1 <- stats::qgamma(u, shape = a0, scale = 1)
  q2 <- stats::qgamma(1 - u, shape = a0, scale = 1)
  mean((q1 - a0) * (q2 - a0))
}

#' Generate Bivariate Erlang Pseudo-Random Numbers (Method 1)
#'
#' Generates pseudo-random vectors from a three-parameter bivariate Erlang
#' distribution using the arithmetic-optimized conjoint summand method.
#' Collapses sums of exponential variates into single logarithms of products
#' of independent uniform variates, requiring at most three logarithm
#' evaluations per pair when \code{n1, n2 <= 500}.
#'
#' @param N Positive integer; number of bivariate vectors to generate.
#' @param n1 Positive integer; shape parameter of the first marginal.
#' @param n2 Positive integer; shape parameter of the second marginal.
#' @param k Integer in \code{0, ..., min(n1, n2)}; number of shared exponential
#'   summands inducing correlation \eqn{\rho = k / \sqrt{n_1 n_2}}.
#' @param theta1 Positive numeric; scale parameter of the first marginal (default \code{1}).
#' @param theta2 Positive numeric; scale parameter of the second marginal (default \code{1}).
#' @param mu1 Numeric; location shift of the first marginal (default \code{0}).
#' @param mu2 Numeric; location shift of the second marginal (default \code{0}).
#'
#' @return An \code{N x 2} numeric matrix with columns \code{G1} and \code{G2}.
#'
#' @references
#' Sulewski, P. (2022). Two methods of conjoint summands of generating bivariate and
#' trivariate normal pseudo-random numbers. \emph{Journal of Statistical Computation
#' and Simulation}, 92(8), 1714--1739.
#'
#' @examples
#' set.seed(2026)
#' X <- rgamma_biv_erlang(10000, n1 = 6, n2 = 9, k = 3, theta1 = 2, theta2 = 1)
#' cor(X) # Theoretical correlation: 3 / sqrt(54) = 0.4082
#'
#' @export
rgamma_biv_erlang <- function(N, n1, n2, k,
                              theta1 = 1, theta2 = 1, mu1 = 0, mu2 = 0) {
  if (length(N) != 1 || N < 1 || N %% 1 != 0) {
    stop("Sample size 'N' must be a positive integer.")
  }
  if (n1 < 1 || n2 < 1 || n1 %% 1 != 0 || n2 %% 1 != 0) {
    stop("Shape parameters 'n1' and 'n2' must be positive integers.")
  }
  if (k < 0 || k > min(n1, n2) || k %% 1 != 0) {
    stop(sprintf("Shared count 'k' must be an integer in [0, %d].", min(n1, n2)))
  }
  if (theta1 <= 0 || theta2 <= 0) {
    stop("Scale parameters 'theta1' and 'theta2' must be strictly positive.")
  }

  N  <- as.integer(N)
  n1 <- as.integer(n1)
  n2 <- as.integer(n2)
  k  <- as.integer(k)

  E0 <- .sum_exp_fast(N, k)
  E1 <- .sum_exp_fast(N, n1 - k)
  E2 <- .sum_exp_fast(N, n2 - k)

  G1 <- theta1 * (E1 + E0) + mu1
  G2 <- theta2 * (E2 + E0) + mu2

  cbind(G1 = G1, G2 = G2)
}

#' Generate Bivariate Gamma Pseudo-Random Numbers via Conjoint Summands (Method 2)
#'
#' Generates exact pseudo-random vectors from a three-parameter bivariate gamma
#' distribution with arbitrary positive shape parameters \code{alpha1}, \code{alpha2}
#' and target Pearson correlation \code{rho}. Uses quantile-free additive conjoint
#' components for \code{rho >= 0} and antithetic shared components for \code{rho < 0}.
#'
#' @param N Positive integer; number of bivariate vectors to generate.
#' @param alpha1 Positive numeric; shape parameter of the first marginal.
#' @param alpha2 Positive numeric; shape parameter of the second marginal.
#' @param rho Numeric; target Pearson correlation coefficient within the theoretical
#'   feasibility interval \eqn{[\rho_{\min}, \rho_{\max}]}.
#' @param theta1 Positive numeric; scale parameter of the first marginal (default \code{1}).
#' @param theta2 Positive numeric; scale parameter of the second marginal (default \code{1}).
#' @param mu1 Numeric; location shift of the first marginal (default \code{0}).
#' @param mu2 Numeric; location shift of the second marginal (default \code{0}).
#' @param tol Positive numeric; numerical tolerance for boundary checks (default \code{1e-12}).
#'
#' @return An \code{N x 2} numeric matrix with columns \code{G1} and \code{G2}.
#'
#' @references
#' Kundu, D., & Gupta, R. D. (2007). A convenient way of generating gamma random
#' variables using generalized exponential distribution. \emph{Computational Statistics
#' & Data Analysis}, 51(6), 2796--2802.
#'
#' Sulewski, P. (2022). Two methods of conjoint summands of generating bivariate and
#' trivariate normal pseudo-random numbers. \emph{Journal of Statistical Computation
#' and Simulation}, 92(8), 1714--1739.
#'
#' @examples
#' set.seed(2026)
#' # Positive correlation (quantile-free)
#' X_pos <- rgamma_biv(10000, alpha1 = 2.5, alpha2 = 7.5, rho = 0.45)
#' cor(X_pos)
#'
#' # Negative correlation (antithetic shared component)
#' X_neg <- rgamma_biv(10000, alpha1 = 3.0, alpha2 = 5.0, rho = -0.45)
#' cor(X_neg)
#'
#' @export
rgamma_biv <- function(N, alpha1, alpha2, rho,
                       theta1 = 1, theta2 = 1, mu1 = 0, mu2 = 0,
                       tol = 1e-12) {
  if (length(N) != 1 || N < 1 || N %% 1 != 0) {
    stop("Sample size 'N' must be a positive integer.")
  }
  if (alpha1 <= 0 || alpha2 <= 0) {
    stop("Shape parameters 'alpha1' and 'alpha2' must be strictly positive.")
  }
  if (theta1 <= 0 || theta2 <= 0) {
    stop("Scale parameters 'theta1' and 'theta2' must be strictly positive.")
  }

  N <- as.integer(N)
  a_min <- min(alpha1, alpha2)
  denom <- sqrt(alpha1 * alpha2)
  rho_max <- a_min / denom

  if (rho >= 0) {
    # --- Positive correlation branch (quantile-free) ---
    if (rho > rho_max + tol) {
      stop(sprintf("For given shape parameters, positive 'rho' must not exceed %.6f.", rho_max))
    }
    rho_clamped <- min(max(rho, 0), rho_max)
    alpha0 <- rho_clamped * denom

    rem1 <- max(0, alpha1 - alpha0)
    rem2 <- max(0, alpha2 - alpha0)

    V0 <- if (alpha0 > tol) stats::rgamma(N, shape = alpha0, scale = 1) else NULL
    V1 <- if (rem1 > tol)   stats::rgamma(N, shape = rem1,   scale = 1) else NULL
    V2 <- if (rem2 > tol)   stats::rgamma(N, shape = rem2,   scale = 1) else NULL

    X1 <- if (is.null(V0)) V1 else if (is.null(V1)) V0 else (V1 + V0)
    X2 <- if (is.null(V0)) V2 else if (is.null(V2)) V0 else (V2 + V0)
  } else {
    # --- Negative correlation branch (antithetic shared component) ---
    rho_min <- .antithetic_gamma_cov(a_min) / denom
    if (rho < rho_min - tol) {
      stop(sprintf("For given shape parameters, negative 'rho' must lie in [%.6f, 0).", rho_min))
    }
    rho_clamped <- max(rho, rho_min)
    if (abs(rho_clamped - rho_min) <= tol) {
      alpha0 <- a_min
    } else {
      target_cov <- rho_clamped * denom
      alpha0 <- stats::uniroot(
        function(a0) .antithetic_gamma_cov(a0) - target_cov,
        interval = c(1e-7, a_min),
        tol = 1e-9
      )$root
    }

    rem1 <- max(0, alpha1 - alpha0)
    rem2 <- max(0, alpha2 - alpha0)

    U0   <- stats::runif(N)
    V0_1 <- stats::qgamma(U0, shape = alpha0, scale = 1)
    V0_2 <- stats::qgamma(1 - U0, shape = alpha0, scale = 1)

    V1 <- if (rem1 > tol) stats::rgamma(N, shape = rem1, scale = 1) else NULL
    V2 <- if (rem2 > tol) stats::rgamma(N, shape = rem2, scale = 1) else NULL

    X1 <- if (is.null(V1)) V0_1 else (V1 + V0_1)
    X2 <- if (is.null(V2)) V0_2 else (V2 + V0_2)
  }

  G1 <- theta1 * X1 + mu1
  G2 <- theta2 * X2 + mu2

  cbind(G1 = G1, G2 = G2)
}
