library(conjointGamma)
library(copula)
library(MASS)
library(microbenchmark)

set.seed(2026)
N_sim <- 1e5
n_rep <- 30


# 1. COMPETING TRIVARIATE GENERATORS

rgamma_triv_norta <- function(N, alphas, R) {
  Z <- mvrnorm(N, mu = c(0, 0, 0), Sigma = R)
  U <- pnorm(Z)
  cbind(qgamma(U[, 1], shape = alphas[1], scale = 1),
        qgamma(U[, 2], shape = alphas[2], scale = 1),
        qgamma(U[, 3], shape = alphas[3], scale = 1))
}

rgamma_triv_gcop <- function(N, alphas, R) {
  mv <- mvdc(normalCopula(c(R[1, 2], R[1, 3], R[2, 3]), dim = 3, dispstr = "un"),
             c("gamma", "gamma", "gamma"),
             list(list(shape = alphas[1], scale = 1),
                  list(shape = alphas[2], scale = 1),
                  list(shape = alphas[3], scale = 1)))
  rMvdc(N, mv)
}

rgamma_triv_ccop <- function(N, alphas, mean_rho) {
  if (mean_rho <= 0) return(NULL)
  tau <- (2 / pi) * asin(mean_rho)
  theta_c <- iTau(claytonCopula(dim = 3), tau)
  mv <- mvdc(claytonCopula(theta_c, dim = 3),
             c("gamma", "gamma", "gamma"),
             list(list(shape = alphas[1], scale = 1),
                  list(shape = alphas[2], scale = 1),
                  list(shape = alphas[3], scale = 1)))
  rMvdc(N, mv)
}


# 2. TRIVARIATE PARAMETER REGIMES (5 Scenarios)

make_R <- function(r12, r13, r23) {
  matrix(c(1, r12, r13, r12, 1, r23, r13, r23, 1), nrow = 3, byrow = TRUE)
}

scenarios_3d <- list(
  list(name = "Small shapes ($\\alpha_j \\le 1$)", alphas = c(0.6, 0.8, 1.0),
       rhos = c(0.3, 0.2, 0.4), is_int = FALSE),
  list(name = "Asymmetric shapes",                alphas = c(2.5, 7.5, 15.0),
       rhos = c(0.4, 0.3, 0.5), is_int = FALSE),
  list(name = "High equicorrelation",             alphas = c(10, 10, 10),
       rhos = c(0.8, 0.8, 0.8), is_int = TRUE, k_pairs = c(0, 0, 0), k0 = 8),
  list(name = "Large shapes ($\\alpha_j = 50$)",   alphas = c(50, 50, 50),
       rhos = c(0.6, 0.6, 0.6), is_int = TRUE, k_pairs = c(0, 0, 0), k0 = 30),
  list(name = "Negative correlations",            alphas = c(5.0, 5.0, 5.0),
       rhos = c(-0.35, -0.35, 0.40), is_int = FALSE)
)

cat("Running trivariate sensitivity analysis across 5 parameter regimes...\n")


# 3. BENCHMARKING AND TABLE EXPORT TO 'inst/output/Benchmarks_Table_11.tex'

rows_tex_3d <- sapply(scenarios_3d, function(sc) {
  R_mat <- make_R(sc$rhos[1], sc$rhos[2], sc$rhos[3])

  sample_conj <- rgamma_triv(N_sim, alphas = sc$alphas, R = R_mat)
  max_err <- max(abs(cor(sample_conj) - R_mat))

  expr_list <- list(
    Method2 = substitute(rgamma_triv(N_sim, alphas = AL, R = RM),
                         list(AL = sc$alphas, RM = R_mat)),
    NORTA   = substitute(rgamma_triv_norta(N_sim, AL, RM),
                         list(AL = sc$alphas, RM = R_mat)),
    GCop    = substitute(rgamma_triv_gcop(N_sim, AL, RM),
                         list(AL = sc$alphas, RM = R_mat))
  )

  if (all(sc$rhos > 0)) {
    expr_list$CCop <- substitute(rgamma_triv_ccop(N_sim, AL, MR),
                                 list(AL = sc$alphas, MR = mean(sc$rhos)))
  }
  if (sc$is_int && all(sc$rhos >= 0)) {
    expr_list$Method1 <- substitute(rgamma_triv_erlang(N_sim, ns = NS, k_pairs = KP, k0 = K0),
                                    list(NS = sc$alphas, KP = sc$k_pairs, K0 = sc$k0))
  }

  mb <- microbenchmark(list = expr_list, times = n_rep)
  sm <- summary(mb, unit = "ms")
  get_med <- function(nm) if (nm %in% sm$expr) sprintf("%.2f", sm$median[sm$expr == nm]) else "--"

  t_m1   <- get_med("Method1")
  t_m2   <- get_med("Method2")
  t_nort <- get_med("NORTA")
  t_gcop <- get_med("GCop")
  t_ccop <- get_med("CCop")

  alpha_str <- sprintf("$(%.1f, %.1f, %.1f)$", sc$alphas[1], sc$alphas[2], sc$alphas[3])
  rho_str   <- sprintf("$(%+.2f, %+.2f, %+.2f)$", sc$rhos[1], sc$rhos[2], sc$rhos[3])

  sprintf("%-28s & %s & %s & %.4f & %s & %s & %s & %s & %s \\\\",
          sc$name, alpha_str, rho_str, max_err, t_m1, t_m2, t_nort, t_gcop, t_ccop)
})

out_dir <- file.path("inst", "output")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
out_file <- file.path(out_dir, "Benchmarks_Table_11.tex")

tex_lines_3d <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  "\\scriptsize",
  "\\setlength{\\tabcolsep}{3.0pt}",
  "\\caption{Trivariate sensitivity analysis of median execution times (in ms, $N = 10^5$, $30$ replications) and maximum absolute correlation error ($\\max_{i<j}|\\hat{\\rho}_{ij} - \\rho_{ij}|$ of Method~2) across diverse parameter regimes: Method~1 (Erlang), Method~2 (Conjoint), Direct NORTA, Gaussian copula (GC), and Clayton copula (CC).}",
  "\\label{tab:sensitivity_3d}",
  "\\begin{tabular}{lcccccccc}",
  "\\toprule",
  "Regime & $(\\alpha_1, \\alpha_2, \\alpha_3)$ & $(\\rho_{12}, \\rho_{13}, \\rho_{23})$ & Max Err. & M1 & M2 & NORTA & GC & CC \\\\",
  "\\midrule",
  rows_tex_3d,
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table}"
)

writeLines(tex_lines_3d, out_file)
cat("Successfully exported Section 5.3 table to:", normalizePath(out_file), "\n")
