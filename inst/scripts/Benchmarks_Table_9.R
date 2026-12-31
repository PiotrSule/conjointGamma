library(conjointGamma)
library(copula)
library(MASS)
library(microbenchmark)

set.seed(2026)
N_sim <- 1e5
n_rep <- 30

# 1. COMPETING BENCHMARK GENERATORS
# Competitor 1: Schmeiser-Lal (1982) Beta-Gamma mixture algorithm (2D)

rgamma_biv_schmeiser_lal <- function(N, a1, a2, rho, t1, t2) {
  a_min <- min(a1, a2)
  lam <- rho * sqrt(a1 * a2) / a_min
  W <- rbeta(N, shape1 = lam * a_min, shape2 = (1 - lam) * a_min)
  a_shared <- W * a_min
  Z  <- rgamma(N, shape = a_shared, scale = 1)
  Y1 <- rgamma(N, shape = a1 - a_shared, scale = 1)
  Y2 <- rgamma(N, shape = a2 - a_shared, scale = 1)
  cbind(t1 * (Y1 + Z), t2 * (Y2 + Z))
}

# Competitor 2: Direct NORTA (MASS::mvrnorm + pnorm + qgamma)

rgamma_biv_norta <- function(N, a1, a2, rho, t1, t2) {
  Z <- mvrnorm(N, mu = c(0, 0), Sigma = matrix(c(1, rho, rho, 1), 2, 2))
  U <- pnorm(Z)
  cbind(qgamma(U[, 1], shape = a1, scale = t1),
        qgamma(U[, 2], shape = a2, scale = t2))
}

rgamma_triv_norta <- function(N, alphas, R, thetas) {
  Z <- mvrnorm(N, mu = c(0, 0, 0), Sigma = R)
  U <- pnorm(Z)
  cbind(qgamma(U[, 1], shape = alphas[1], scale = thetas[1]),
        qgamma(U[, 2], shape = alphas[2], scale = thetas[2]),
        qgamma(U[, 3], shape = alphas[3], scale = thetas[3]))
}

# Competitor 3: Gaussian Copula (copula package)

rgamma_biv_gcop <- function(N, a1, a2, rho, t1, t2) {
  mv <- mvdc(normalCopula(rho, dim = 2), c("gamma", "gamma"),
             list(list(shape = a1, scale = t1),
                  list(shape = a2, scale = t2)))
  rMvdc(N, mv)
}

rgamma_triv_gcop <- function(N, alphas, R, thetas) {
  mv <- mvdc(normalCopula(c(R[1, 2], R[1, 3], R[2, 3]), dim = 3, dispstr = "un"),
             c("gamma", "gamma", "gamma"),
             list(list(shape = alphas[1], scale = thetas[1]),
                  list(shape = alphas[2], scale = thetas[2]),
                  list(shape = alphas[3], scale = thetas[3])))
  rMvdc(N, mv)
}

# Competitor 4: Clayton Copula (copula package)

rgamma_biv_ccop <- function(N, a1, a2, theta_c, t1, t2) {
  mv <- mvdc(claytonCopula(theta_c, dim = 2), c("gamma", "gamma"),
             list(list(shape = a1, scale = t1),
                  list(shape = a2, scale = t2)))
  rMvdc(N, mv)
}

rgamma_triv_ccop <- function(N, alphas, theta_c, thetas) {
  mv <- mvdc(claytonCopula(theta_c, dim = 3), c("gamma", "gamma", "gamma"),
             list(list(shape = alphas[1], scale = thetas[1]),
                  list(shape = alphas[2], scale = thetas[2]),
                  list(shape = alphas[3], scale = thetas[3])))
  rMvdc(N, mv)
}


# 2. RUN KS GOODNESS-OF-FIT TESTS AND TIMING BENCHMARKS (2D & 3D)

safe_ks_pval <- function(x, shape, scale) {
  suppressWarnings(ks.test(x, "pgamma", shape = shape, scale = scale)$p.value)
}

# Bivariate (2D)

ks_2d <- c(
  safe_ks_pval(rgamma_biv_erlang(N_sim, 5, 5, 3, theta1 = 2, theta2 = 3)[, 1],   5, 2),
  safe_ks_pval(rgamma_biv(N_sim, 5, 5, 0.6, theta1 = 2, theta2 = 3)[, 1],        5, 2),
  safe_ks_pval(rgamma_biv_schmeiser_lal(N_sim, 5, 5, 0.6, 2, 3)[, 1],            5, 2),
  safe_ks_pval(rgamma_biv_norta(N_sim, 5, 5, 0.6, 2, 3)[, 1],                    5, 2),
  safe_ks_pval(rgamma_biv_gcop(N_sim, 5, 5, 0.6, 2, 3)[, 1],                     5, 2),
  safe_ks_pval(rgamma_biv_ccop(N_sim, 5, 5, 1.5, 2, 3)[, 1],                     5, 2)
)

mb_2d <- microbenchmark(
  `Method 1 (Erlang)`   = rgamma_biv_erlang(N_sim, 5, 5, 3, theta1 = 2, theta2 = 3),
  `Method 2 (Conjoint)` = rgamma_biv(N_sim, 5, 5, 0.6, theta1 = 2, theta2 = 3),
  `Schmeiser--Lal`      = rgamma_biv_schmeiser_lal(N_sim, 5, 5, 0.6, 2, 3),
  `Direct NORTA`        = rgamma_biv_norta(N_sim, 5, 5, 0.6, 2, 3),
  `Gaussian Copula`     = rgamma_biv_gcop(N_sim, 5, 5, 0.6, 2, 3),
  `Clayton Copula`      = rgamma_biv_ccop(N_sim, 5, 5, 1.5, 2, 3),
  times = n_rep
)

# Trivariate (3D)

alphas_3d <- c(6, 8, 10)
thetas_3d <- c(1.5, 2.0, 0.5)
R_3d <- matrix(c(1.0, 0.5, 0.4,
                 0.5, 1.0, 0.6,
                 0.4, 0.6, 1.0), nrow = 3, byrow = TRUE)

ks_3d <- c(
  safe_ks_pval(rgamma_triv_erlang(N_sim, c(6, 6, 6), c(1, 1, 2), 1, thetas = thetas_3d)[, 1], 6, 1.5),
  safe_ks_pval(rgamma_triv(N_sim, alphas_3d, R_3d, thetas = thetas_3d)[, 1],                 6, 1.5),
  safe_ks_pval(rgamma_triv_norta(N_sim, alphas_3d, R_3d, thetas_3d)[, 1],                    6, 1.5),
  safe_ks_pval(rgamma_triv_gcop(N_sim, alphas_3d, R_3d, thetas_3d)[, 1],                     6, 1.5),
  safe_ks_pval(rgamma_triv_ccop(N_sim, alphas_3d, 1.2, thetas_3d)[, 1],                      6, 1.5)
)

mb_3d <- microbenchmark(
  `Method 1 (Erlang)`   = rgamma_triv_erlang(N_sim, c(6, 6, 6), c(1, 1, 2), 1, thetas = thetas_3d),
  `Method 2 (Conjoint)` = rgamma_triv(N_sim, alphas_3d, R_3d, thetas = thetas_3d),
  `Direct NORTA`        = rgamma_triv_norta(N_sim, alphas_3d, R_3d, thetas_3d),
  `Gaussian Copula`     = rgamma_triv_gcop(N_sim, alphas_3d, R_3d, thetas_3d),
  `Clayton Copula`      = rgamma_triv_ccop(N_sim, alphas_3d, 1.2, thetas_3d),
  times = n_rep
)


# 3. EXPORT TO 'inst/output/Benchmarks_Table_9.tex'

extract_stats <- function(mb_obj, ks_vec, dim_label) {
  sm <- summary(mb_obj, unit = "ms")
  ref_med <- sm$median[sm$expr == "Gaussian Copula"]
  data.frame(
    Dim     = dim_label,
    Method  = as.character(sm$expr),
    Median  = sm$median,
    IQR     = sm$uq - sm$lq,
    Speedup = ref_med / sm$median,
    KS_pval = ks_vec
  )
}

tab_res <- rbind(extract_stats(mb_2d, ks_2d, "Bivariate"),
                 extract_stats(mb_3d, ks_3d, "Trivariate"))

out_dir <- file.path("inst", "output")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
out_file <- file.path(out_dir, "Benchmarks_Table_9.tex")

rows_tex <- sapply(1:nrow(tab_res), function(i) {
  r <- tab_res[i, ]
  dim_col <- if (i %in% c(1, 7)) r$Dim else ""
  line <- sprintf("%-10s & %-19s & %.2f & %.2f & $%.2f\\times$ & %.3f \\\\",
                  dim_col, r$Method, r$Median, r$IQR, r$Speedup, r$KS_pval)
  if (i == 6) c(line, "\\midrule") else line
})

tex_lines <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  "\\small",
  "\\setlength{\\tabcolsep}{5pt}",
  "\\caption{Execution time benchmarks (in milliseconds) for generating $N = 10^5$ bivariate and trivariate gamma vectors in R ($30$ replications), comparing the proposed methods against the Schmeiser--Lal algorithm (2D), Direct NORTA, Gaussian copula, and Clayton copula generators.}",
  "\\label{tab:benchmarks}",
  "\\begin{tabular}{llcccc}",
  "\\toprule",
  "Dimension & Method & Median (ms) & IQR (ms) & Speedup & KS $p$-value \\\\",
  "\\midrule",
  unlist(rows_tex),
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table}"
)

writeLines(tex_lines, out_file)
cat("Successfully exported Section 5.1 benchmark table to:", normalizePath(out_file), "\n")
