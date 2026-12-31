#' Generate Trivariate Erlang Pseudo-Random Numbers (Method 1)
#'
#' Generates pseudo-random vectors from a three-parameter trivariate Erlang
#' distribution using the arithmetic-optimized conjoint summand method.
#' Collapses sums of exponential variates into logarithms of products of
#' independent uniform variates, requiring at most seven logarithm evaluations
#' per trivariate vector when all component counts are \code{<= 500}.
#'
#' @param N Positive integer; number of trivariate vectors to generate.
#' @param ns Integer vector of length 3; marginal shape parameters \eqn{(n_1, n_2, n_3)}.
#' @param k_pairs Non-negative integer vector of length 3; pairwise shared exponential
#'   counts \eqn{(k_{12}, k_{13}, k_{23})}.
#' @param k0 Non-negative integer; global shared exponential count across all three
#'   dimensions.
#' @param thetas Positive numeric vector of length 3; marginal scale parameters
#'   \eqn{(\theta_1, \theta_2, \theta_3)} (default \code{c(1, 1, 1)}).
#' @param mus Numeric vector of length 3; marginal location shifts
#'   \eqn{(\mu_1, \mu_2, \mu_3)} (default \code{c(0, 0, 0)}).
#'
#' @return An \code{N x 3} numeric matrix with columns \code{G1}, \code{G2}, and \code{G3}.
#'
#' @references
#' Sulewski, P. (2022). Two methods of conjoint summands of generating bivariate and
#' trivariate normal pseudo-random numbers. \emph{Journal of Statistical Computation
#' and Simulation}, 92(8), 1714--1739.
#'
#' @examples
#' set.seed(2026)
#' X <- rgamma_triv_erlang(10000, ns = c(4, 6, 3), k_pairs = c(1, 0, 1), k0 = 1)
#' cor(X)
#'
#' @export
rgamma_triv_erlang <- function(N, ns, k_pairs, k0,
                               thetas = c(1, 1, 1), mus = c(0, 0, 0)) {
  if (length(N) != 1 || N < 1 || N %% 1 != 0) {
    stop("Sample size 'N' must be a positive integer.")
  }
  if (length(ns) != 3 || any(ns < 1) || any(ns %% 1 != 0)) {
    stop("'ns' must be an integer vector of length 3 with positive elements.")
  }
  if (length(k_pairs) != 3 || any(k_pairs < 0) || any(k_pairs %% 1 != 0)) {
    stop("'k_pairs' must be a non-negative integer vector of length 3.")
  }
  if (length(k0) != 1 || k0 < 0 || k0 %% 1 != 0) {
    stop("'k0' must be a non-negative integer.")
  }
  if (length(thetas) != 3 || any(thetas <= 0)) {
    stop("'thetas' must be a numeric vector of length 3 with strictly positive elements.")
  }
  if (length(mus) != 3) {
    stop("'mus' must be a numeric vector of length 3.")
  }

  N   <- as.integer(N)
  ns  <- as.integer(ns)
  k12 <- as.integer(k_pairs[1])
  k13 <- as.integer(k_pairs[2])
  k23 <- as.integer(k_pairs[3])
  k0  <- as.integer(k0)

  m1 <- ns[1] - k12 - k13 - k0
  m2 <- ns[2] - k12 - k23 - k0
  m3 <- ns[3] - k13 - k23 - k0

  if (any(c(m1, m2, m3) < 0L)) {
    stop("Idiosyncratic counts (ns[j] - sum(k_pairs) - k0) must be non-negative.")
  }

  V0  <- .sum_exp_fast(N, k0)
  V12 <- .sum_exp_fast(N, k12)
  V13 <- .sum_exp_fast(N, k13)
  V23 <- .sum_exp_fast(N, k23)
  V1  <- .sum_exp_fast(N, m1)
  V2  <- .sum_exp_fast(N, m2)
  V3  <- .sum_exp_fast(N, m3)

  G1 <- thetas[1] * (V1 + V12 + V13 + V0) + mus[1]
  G2 <- thetas[2] * (V2 + V12 + V23 + V0) + mus[2]
  G3 <- thetas[3] * (V3 + V13 + V23 + V0) + mus[3]

  cbind(G1 = G1, G2 = G2, G3 = G3)
}

#' Generate Trivariate Gamma Pseudo-Random Numbers via Conjoint Summands (Method 2)
#'
#' Generates exact pseudo-random vectors from a three-parameter trivariate gamma
#' distribution with arbitrary positive shape parameters \code{alphas} and target
#' correlation matrix \code{R}. For non-negative correlation matrices, decomposes
#' variates into global (\code{V0}), pairwise (\code{V12, V13, V23}), and
#' idiosyncratic (\code{V1, V2, V3}) gamma components, allowing direct control
#' over trivariate co-skewness via \code{alpha0}. Also supports mixed negative
#' correlations where one variable is counter-monotonically coupled with the
#' remaining two.
#'
#' @param N Positive integer; number of trivariate vectors to generate.
#' @param alphas Positive numeric vector of length 3; marginal shape parameters
#'   \eqn{(\alpha_1, \alpha_2, \alpha_3)}.
#' @param R A \code{3 x 3} symmetric positive-definite correlation matrix with
#'   unit diagonal.
#' @param alpha0 Optional non-negative numeric; global shared shape parameter
#'   controlling trivariate co-skewness \eqn{\mu_{1,1,1} = 2\alpha_0}. If
#'   \code{NULL} (default), set to the lower feasibility bound to minimize active
#'   components.
#' @param thetas Positive numeric vector of length 3; marginal scale parameters
#'   (default \code{c(1, 1, 1)}).
#' @param mus Numeric vector of length 3; marginal location shifts
#'   (default \code{c(0, 0, 0)}).
#' @param tol Positive numeric; numerical tolerance for feasibility boundary checks
#'   (default \code{1e-12}).
#'
#' @return An \code{N x 3} numeric matrix with columns \code{G1}, \code{G2}, and \code{G3}.
#'
#' @references
#' Mathai, A. M., & Moschopoulos, P. G. (1992). A form of multivariate gamma
#' distribution. \emph{Annals of the Institute of Statistical Mathematics}, 44(1), 97--106.
#'
#' Sulewski, P. (2022). Two methods of conjoint summands of generating bivariate and
#' trivariate normal pseudo-random numbers. \emph{Journal of Statistical Computation
#' and Simulation}, 92(8), 1714--1739.
#'
#' @examples
#' set.seed(2026)
#' R <- matrix(c(1.0, 0.5, 0.4,
#'               0.5, 1.0, 0.6,
#'               0.4, 0.6, 1.0), nrow = 3, byrow = TRUE)
#' X <- rgamma_triv(10000, alphas = c(6, 8, 10), R = R)
#' cor(X)
#'
#' @export
rgamma_triv <- function(N, alphas, R, alpha0 = NULL,
                        thetas = c(1, 1, 1), mus = c(0, 0, 0),
                        tol = 1e-12) {
  if (length(N) != 1 || N < 1 || N %% 1 != 0) {
    stop("Sample size 'N' must be a positive integer.")
  }
  if (length(alphas) != 3 || any(alphas <= 0)) {
    stop("'alphas' must be a numeric vector of length 3 with strictly positive elements.")
  }
  if (!is.matrix(R) || !all(dim(R) == c(3, 3)) ||
      max(abs(R - t(R))) > tol || max(abs(diag(R) - 1)) > tol) {
    stop("'R' must be a symmetric 3x3 correlation matrix with unit diagonal.")
  }
  if (length(thetas) != 3 || any(thetas <= 0)) {
    stop("'thetas' must be a numeric vector of length 3 with strictly positive elements.")
  }
  if (length(mus) != 3) {
    stop("'mus' must be a numeric vector of length 3.")
  }

  N  <- as.integer(N)
  a1 <- alphas[1]; a2 <- alphas[2]; a3 <- alphas[3]
  r12 <- R[1, 2]; r13 <- R[1, 3]; r23 <- R[2, 3]

  if (r12 >= -tol && r13 >= -tol && r23 >= -tol) {
    # --- Non-negative correlation branch ---
    r12 <- max(0, r12); r13 <- max(0, r13); r23 <- max(0, r23)
    c12 <- r12 * sqrt(a1 * a2)
    c13 <- r13 * sqrt(a1 * a3)
    c23 <- r23 * sqrt(a2 * a3)

    low_bound <- max(0, c12 + c13 - a1, c12 + c23 - a2, c13 + c23 - a3)
    upp_bound <- min(c12, c13, c23)

    if (low_bound > upp_bound + tol) {
      stop(sprintf(
        "Target correlation matrix is infeasible for given shape parameters (required %.6f <= %.6f).",
        low_bound, upp_bound
      ))
    }

    if (is.null(alpha0)) {
      alpha0 <- low_bound
    } else {
      if (alpha0 < low_bound - tol || alpha0 > upp_bound + tol) {
        stop(sprintf("'alpha0' must lie within the feasibility interval [%.6f, %.6f].",
                     low_bound, upp_bound))
      }
      alpha0 <- min(max(alpha0, low_bound), upp_bound)
    }

    a12 <- max(0, c12 - alpha0)
    a13 <- max(0, c13 - alpha0)
    a23 <- max(0, c23 - alpha0)

    ai1 <- max(0, a1 - a12 - a13 - alpha0)
    ai2 <- max(0, a2 - a12 - a23 - alpha0)
    ai3 <- max(0, a3 - a13 - a23 - alpha0)

    r_comp <- function(shp) if (shp > tol) stats::rgamma(N, shape = shp, scale = 1) else numeric(N)

    V0  <- r_comp(alpha0)
    V12 <- r_comp(a12); V13 <- r_comp(a13); V23 <- r_comp(a23)
    V1  <- r_comp(ai1); V2  <- r_comp(ai2); V3  <- r_comp(ai3)

    X1 <- V1 + V12 + V13 + V0
    X2 <- V2 + V12 + V23 + V0
    X3 <- V3 + V13 + V23 + V0

  } else {
    # --- Mixed negative-correlation branch (one variable antithetic to the other two) ---
    neg_signs <- c(r12 < -tol, r13 < -tol, r23 < -tol)
    if (sum(neg_signs) != 2L) {
      stop("Negative correlations in 3D require exactly two negative pairwise correlations and one non-negative correlation.")
    }

    # Identify which index (1, 2, or 3) is negatively correlated with the other two
    if (r12 < -tol && r13 < -tol) {
      idx_neg <- 1L; idx_pos <- c(2L, 3L)
    } else if (r12 < -tol && r23 < -tol) {
      idx_neg <- 2L; idx_pos <- c(1L, 3L)
    } else {
      idx_neg <- 3L; idx_pos <- c(1L, 2L)
    }

    a_neg <- alphas[idx_neg]
    a_p1  <- alphas[idx_pos[1]]
    a_p2  <- alphas[idx_pos[2]]

    cov_n1 <- R[idx_neg, idx_pos[1]] * sqrt(a_neg * a_p1)
    cov_n2 <- R[idx_neg, idx_pos[2]] * sqrt(a_neg * a_p2)
    cov_12 <- R[idx_pos[1], idx_pos[2]] * sqrt(a_p1 * a_p2)

    if (abs(cov_n1 - cov_n2) > 1e-4) {
      warning("For single-global antithetic coupling, Cov(X_neg, X_p1) and Cov(X_neg, X_p2) should be equal; calibrating to their average.")
    }
    target_neg_cov <- 0.5 * (cov_n1 + cov_n2)
    a_min_all <- min(alphas)
    min_possible_cov <- .antithetic_gamma_cov(a_min_all)

    if (target_neg_cov < min_possible_cov - tol) {
      stop("Target negative covariance exceeds the countermonotonic lower bound for given shape parameters.")
    }

    if (is.null(alpha0)) {
      alpha0 <- stats::uniroot(
        function(a0) .antithetic_gamma_cov(a0) - target_neg_cov,
        interval = c(1e-7, a_min_all),
        tol = 1e-9
      )$root
    }

    a_pair <- max(0, cov_12 - alpha0)
    rem_neg <- max(0, a_neg - alpha0)
    rem_p1  <- max(0, a_p1 - alpha0 - a_pair)
    rem_p2  <- max(0, a_p2 - alpha0 - a_pair)

    if (rem_p1 < -tol || rem_p2 < -tol) {
      stop("Infeasible correlation structure: residual shape parameters are negative.")
    }
    U0     <- stats::runif(N)
    V0_neg <- stats::qgamma(U0, shape = alpha0, scale = 1)
    V0_pos <- stats::qgamma(1 - U0, shape = alpha0, scale = 1)
    r_comp <- function(shp) if (shp > tol) stats::rgamma(N, shape = shp, scale = 1) else numeric(N)
    V_pair <- r_comp(a_pair)
    X_list <- vector("list", 3L)
    X_list[[idx_neg]]    <- r_comp(rem_neg) + V0_neg
    X_list[[idx_pos[1]]] <- r_comp(rem_p1) + V_pair + V0_pos
    X_list[[idx_pos[2]]] <- r_comp(rem_p2) + V_pair + V0_pos
    X1 <- X_list[[1L]]; X2 <- X_list[[2L]]; X3 <- X_list[[3L]]
  }
  G1 <- thetas[1] * X1 + mus[1]
  G2 <- thetas[2] * X2 + mus[2]
  G3 <- thetas[3] * X3 + mus[3]
  cbind(G1 = G1, G2 = G2, G3 = G3)
}
