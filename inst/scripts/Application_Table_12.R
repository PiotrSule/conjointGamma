library(conjointGamma)
library(copula)
library(MASS)
library(microbenchmark)

set.seed(2026)
N <- 1e6

# 1. PORTFOLIO PARAMETERS (in million EUR)

alphas <- c(4, 6, 3)
thetas <- c(2.5, 3.0, 4.0)

# Target correlations matching integer Erlang counts (k0 = 1, k12 = 1, k13 = 0, k23 = 1)

r12 <- 2 / sqrt(alphas[1] * alphas[2]) # ~0.4082
r13 <- 1 / sqrt(alphas[1] * alphas[3]) # ~0.2887
r23 <- 2 / sqrt(alphas[2] * alphas[3]) # ~0.4714

R_ins <- matrix(c(1.0, r12, r13,
                  r12, 1.0, r23,
                  r13, r23, 1.0), nrow = 3, byrow = TRUE)

low_b <- 0.0
upp_b <- 1.0

# 2. COMPETING GENERATORS

rgamma_triv_norta_app <- function(N, alphas, R, thetas) {
  Z <- mvrnorm(N, mu = c(0, 0, 0), Sigma = R)
  U <- pnorm(Z)
  cbind(qgamma(U[, 1], shape = alphas[1], scale = thetas[1]),
        qgamma(U[, 2], shape = alphas[2], scale = thetas[2]),
        qgamma(U[, 3], shape = alphas[3], scale = thetas[3]))
}

mv_gcop <- mvdc(normalCopula(c(r12, r13, r23), dim = 3, dispstr = "un"),
                c("gamma", "gamma", "gamma"),
                list(list(shape = alphas[1], scale = thetas[1]),
                     list(shape = alphas[2], scale = thetas[2]),
                     list(shape = alphas[3], scale = thetas[3])))

tau_mean <- (2 / pi) * asin(mean(c(r12, r13, r23)))
mv_ccop <- mvdc(claytonCopula(iTau(claytonCopula(dim = 3), tau_mean), dim = 3),
                c("gamma", "gamma", "gamma"),
                list(list(shape = alphas[1], scale = thetas[1]),
                     list(shape = alphas[2], scale = thetas[2]),
                     list(shape = alphas[3], scale = thetas[3])))

# 3. REPRODUCIBLE RISK METRICS (with fixed seed = 2026)

calc_risk <- function(S) {
  L <- rowSums(S)
  var99 <- as.numeric(quantile(L, 0.99))
  es99  <- mean(L[L >= var99])
  cG <- sweep(S, 2, colMeans(S), "-")
  coskew <- mean(cG[, 1] * cG[, 2] * cG[, 3])
  c(coskew = coskew, VaR_99 = var99, ES_99 = es99)
}

set.seed(2026); res_m1   <- calc_risk(rgamma_triv_erlang(N, ns = alphas, k_pairs = c(1, 0, 1), k0 = 1, thetas = thetas))
set.seed(2026); res_low  <- calc_risk(rgamma_triv(N, alphas = alphas, R = R_ins, alpha0 = low_b, thetas = thetas))
set.seed(2026); res_high <- calc_risk(rgamma_triv(N, alphas = alphas, R = R_ins, alpha0 = upp_b, thetas = thetas))
set.seed(2026); res_nort <- calc_risk(rgamma_triv_norta_app(N, alphas, R_ins, thetas))
set.seed(2026); res_gcop <- calc_risk(rMvdc(N, mv_gcop))
set.seed(2026); res_ccop <- calc_risk(rMvdc(N, mv_ccop))

# 4. TIMING BENCHMARK (10 replications of N = 10^6)

mb_app <- microbenchmark(
  Method1     = rgamma_triv_erlang(N, ns = alphas, k_pairs = c(1, 0, 1), k0 = 1, thetas = thetas),
  Low_Coskew  = rgamma_triv(N, alphas = alphas, R = R_ins, alpha0 = low_b, thetas = thetas),
  High_Coskew = rgamma_triv(N, alphas = alphas, R = R_ins, alpha0 = upp_b, thetas = thetas),
  NORTA       = rgamma_triv_norta_app(N, alphas, R_ins, thetas),
  GCop        = rMvdc(N, mv_gcop),
  CCop        = rMvdc(N, mv_ccop),
  times = 10
)
sm <- summary(mb_app, unit = "ms")
get_t <- function(nm) sm$median[sm$expr == nm]

t_m1   <- get_t("Method1")
t_low  <- get_t("Low_Coskew")
t_high <- get_t("High_Coskew")
t_nort <- get_t("NORTA")
t_gcop <- get_t("GCop")
t_ccop <- get_t("CCop")

# 5. EXPORT TO 'inst/output/Application_Table_12.tex'

out_dir <- file.path("inst", "output")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
out_file <- file.path(out_dir, "Application_Table_12.tex")

rows_tex_6 <- c(
  sprintf("Method 1 (Erlang, $k_0 = 1$)        & %.2f & %.2f & %.2f & %.1f & $%.2f\\times$ \\\\",
          res_m1["coskew"],   res_m1["VaR_99"],   res_m1["ES_99"],   t_m1,   t_gcop / t_m1),
  sprintf("Method 2 (Low $\\alpha_0 = %.1f$)     & %.2f & %.2f & %.2f & %.1f & $%.2f\\times$ \\\\",
          low_b, res_low["coskew"], res_low["VaR_99"], res_low["ES_99"], t_low, t_gcop / t_low),
  sprintf("Method 2 (High $\\alpha_0 = %.1f$)    & %.2f & %.2f & %.2f & %.1f & $%.2f\\times$ \\\\",
          upp_b, res_high["coskew"], res_high["VaR_99"], res_high["ES_99"], t_high, t_gcop / t_high),
  sprintf("Direct NORTA                      & %.2f & %.2f & %.2f & %.1f & $%.2f\\times$ \\\\",
          res_nort["coskew"], res_nort["VaR_99"], res_nort["ES_99"], t_nort, t_gcop / t_nort),
  sprintf("Gaussian Copula (Benchmark)       & %.2f & %.2f & %.2f & %.1f & $1.00\\times$ \\\\",
          res_gcop["coskew"], res_gcop["VaR_99"], res_gcop["ES_99"], t_gcop),
  sprintf("Clayton Copula                    & %.2f & %.2f & %.2f & %.1f & $%.2f\\times$ \\\\",
          res_ccop["coskew"], res_ccop["VaR_99"], res_ccop["ES_99"], t_ccop, t_gcop / t_ccop)
)

tex_lines_6 <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  "\\small",
  "\\setlength{\\tabcolsep}{4.5pt}",
  "\\caption{Reproducible solvency risk estimates ($\\mathrm{VaR}_{0.99}$ and $\\mathrm{ES}_{0.99}$ in million EUR), empirical trivariate co-skewness $\\hat{\\mu}_{1,1,1}^{(G)}$, and median execution times (in ms) for $N = 10^6$ aggregate loss scenarios (\\texttt{set.seed(2026)}).}",
  "\\label{tab:application}",
  "\\begin{tabular}{lccccc}",
  "\\toprule",
  "Model / Regime & $\\hat{\\mu}_{1,1,1}^{(G)}$ & $\\mathrm{VaR}_{0.99}$ & $\\mathrm{ES}_{0.99}$ & Time (ms) & Speedup \\\\",
  "\\midrule",
  rows_tex_6,
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table}"
)

writeLines(tex_lines_6, out_file)
cat("Successfully exported Section 5.4 application table to:", normalizePath(out_file), "\n")
