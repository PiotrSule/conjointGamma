library(conjointGamma)
library(copula)
library(MASS)
library(microbenchmark)

set.seed(2026)
N_sim <- 1e5
n_rep <- 30

# 1. COMPETING BIVARIATE GENERATORS

rgamma_biv_schmeiser_lal <- function(N, a1, a2, rho) {
  a_min <- min(a1, a2)
  lam <- rho * sqrt(a1 * a2) / a_min
  W <- rbeta(N, shape1 = lam * a_min, shape2 = (1 - lam) * a_min)
  a_shared <- W * a_min
  Z  <- rgamma(N, shape = a_shared, scale = 1)
  Y1 <- rgamma(N, shape = a1 - a_shared, scale = 1)
  Y2 <- rgamma(N, shape = a2 - a_shared, scale = 1)
  cbind(Y1 + Z, Y2 + Z)
}

rgamma_biv_norta <- function(N, a1, a2, rho) {
  Z <- mvrnorm(N, mu = c(0, 0), Sigma = matrix(c(1, rho, rho, 1), 2, 2))
  U <- pnorm(Z)
  cbind(qgamma(U[, 1], shape = a1, scale = 1),
        qgamma(U[, 2], shape = a2, scale = 1))
}

rgamma_biv_gcop <- function(N, a1, a2, rho) {
  mv <- mvdc(normalCopula(rho, dim = 2), c("gamma", "gamma"),
             list(list(shape = a1, scale = 1), list(shape = a2, scale = 1)))
  rMvdc(N, mv)
}

rgamma_biv_ccop <- function(N, a1, a2, rho) {
  tau <- (2 / pi) * asin(rho)
  theta_c <- iTau(claytonCopula(dim = 2), tau)
  mv <- mvdc(claytonCopula(theta_c, dim = 2), c("gamma", "gamma"),
             list(list(shape = a1, scale = 1), list(shape = a2, scale = 1)))
  rMvdc(N, mv)
}

# 2. PARAMETER REGIMES DEFINITION

scenarios <- list(
  list(name = "Small shapes ($\\alpha < 1$)", a1 = 0.5, a2 = 0.8,  rho =  0.5, is_int = FALSE),
  list(name = "Asymmetric shapes",           a1 = 2.5, a2 = 12.0, rho =  0.4, is_int = FALSE),
  list(name = "Large shapes ($\\alpha = 50$)", a1 = 50,  a2 = 50,   rho =  0.8, is_int = TRUE),
  list(name = "Negative correlation",        a1 = 5.0, a2 = 5.0,  rho = -0.5, is_int = FALSE)
)

cat("Running bivariate sensitivity analysis across 4 parameter regimes...\n")


# 3. BENCHMARKING AND TABLE EXPORT TO 'inst/output/Benchmarks_Table_10.tex'

rows_tex <- sapply(scenarios, function(sc) {
  sample_conj <- rgamma_biv(N_sim, alpha1 = sc$a1, alpha2 = sc$a2, rho = sc$rho)
  emp_rho <- cor(sample_conj)[1, 2]

  expr_list <- list(
    Method2 = substitute(rgamma_biv(N_sim, alpha1 = A1, alpha2 = A2, rho = RHO),
                         list(A1 = sc$a1, A2 = sc$a2, RHO = sc$rho)),
    NORTA   = substitute(rgamma_biv_norta(N_sim, A1, A2, RHO),
                         list(A1 = sc$a1, A2 = sc$a2, RHO = sc$rho)),
    GCop    = substitute(rgamma_biv_gcop(N_sim, A1, A2, RHO),
                         list(A1 = sc$a1, A2 = sc$a2, RHO = sc$rho)),
    CCop    = substitute(rgamma_biv_ccop(N_sim, A1, A2, RHO),
                         list(A1 = sc$a1, A2 = sc$a2, RHO = sc$rho))
  )

  if (sc$is_int && sc$rho >= 0) {
    k_val <- round(sc$rho * sqrt(sc$a1 * sc$a2))
    expr_list$Method1 <- substitute(rgamma_biv_erlang(N_sim, n1 = N1, n2 = N2, k = K),
                                    list(N1 = sc$a1, N2 = sc$a2, K = k_val))
  }
  if (sc$rho >= 0) {
    expr_list$SL <- substitute(rgamma_biv_schmeiser_lal(N_sim, A1, A2, RHO),
                               list(A1 = sc$a1, A2 = sc$a2, RHO = sc$rho))
  }

  mb <- microbenchmark(list = expr_list, times = n_rep)
  sm <- summary(mb, unit = "ms")
  get_med <- function(nm) if (nm %in% sm$expr) sprintf("%.2f", sm$median[sm$expr == nm]) else "--"

  t_m1   <- get_med("Method1")
  t_m2   <- get_med("Method2")
  t_sl   <- get_med("SL")
  t_nort <- get_med("NORTA")
  t_gcop <- get_med("GCop")
  t_ccop <- get_med("CCop")

  sprintf("%-28s & $(%.1f, %.1f)$ & $%+.2f$ & $%+.3f$ & %s & %s & %s & %s & %s & %s \\\\",
          sc$name, sc$a1, sc$a2, sc$rho, emp_rho, t_m1, t_m2, t_sl, t_nort, t_gcop, t_ccop)
})

out_dir <- file.path("inst", "output")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
out_file <- file.path(out_dir, "Benchmarks_Table_10.tex")

tex_lines <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  "\\scriptsize",
  "\\setlength{\\tabcolsep}{3.5pt}",
  "\\caption{Sensitivity analysis of median execution times (in ms, $N = 10^5$, $30$ replications) and empirical correlation accuracy ($\\hat{\\rho}$ of Method~2) across diverse parameter regimes: Method~1 (Erlang), Method~2 (Conjoint), Schmeiser--Lal (SL), Direct NORTA, Gaussian copula (GC), and Clayton copula (CC).}",
  "\\label{tab:sensitivity}",
  "\\begin{tabular}{lccccccccc}",
  "\\toprule",
  "Regime & $(\\alpha_1, \\alpha_2)$ & $\\rho$ & $\\hat{\\rho}$ & M1 & M2 & SL & NORTA & GC & CC \\\\",
  "\\midrule",
  rows_tex,
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table}"
)

writeLines(tex_lines, out_file)
cat("Successfully exported Section 5.2 table to:", normalizePath(out_file), "\n")
