library(conjointGamma)

set.seed(2026)
N <- 1e6

alphas_3d <- c(6, 8, 10)
R_3d <- matrix(c(1.0, 0.5, 0.4,
                 0.5, 1.0, 0.6,
                 0.4, 0.6, 1.0), nrow = 3, byrow = TRUE)

c12 <- R_3d[1, 2] * sqrt(alphas_3d[1] * alphas_3d[2])
c13 <- R_3d[1, 3] * sqrt(alphas_3d[1] * alphas_3d[3])
c23 <- R_3d[2, 3] * sqrt(alphas_3d[2] * alphas_3d[3])

low_b <- max(0, c12 + c13 - alphas_3d[1], c12 + c23 - alphas_3d[2], c13 + c23 - alphas_3d[3])
upp_b <- min(c12, c13, c23)
alpha0_grid <- seq(low_b, upp_b, length.out = 4)

res_3d <- do.call(rbind, lapply(alpha0_grid, function(a0) {
  X <- rgamma_triv(N, alphas = alphas_3d, R = R_3d, alpha0 = a0)
  tX1 <- X[, 1] - alphas_3d[1]
  tX2 <- X[, 2] - alphas_3d[2]
  tX3 <- X[, 3] - alphas_3d[3]

  th_m111 <- 2 * a0
  th_m211 <- alphas_3d[1] * c23 + 2 * c12 * c13 + 6 * a0

  em_m111 <- mean(tX1 * tX2 * tX3)
  em_m211 <- mean(tX1^2 * tX2 * tX3)
  em_r12  <- cor(X[, 1], X[, 2])

  data.frame(
    alpha0 = a0,
    em_r12 = em_r12,
    th_m111 = th_m111, em_m111 = em_m111,
    th_m211 = th_m211, em_m211 = em_m211
  )
}))

out_dir <- file.path("inst", "output")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
out_file <- file.path(out_dir, "Moments_Table_7.tex")

rows_3d_tex <- sapply(1:nrow(res_3d), function(i) {
  r <- res_3d[i, ]
  sprintf("%.3f & %.4f & %.3f & %.3f & %.3f & %.3f \\\\",
          r$alpha0, r$em_r12, r$th_m111, r$em_m111, r$th_m211, r$em_m211)
})

tex_3d <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  "\\small",
  "\\caption{Effect of the global conjoint parameter $\\alpha_0$ on empirical pairwise correlation $\\hat{\\rho}_{12}$ (target $\\rho_{12} = 0.50$) and trivariate mixed central moments ($N = 10^6$, $\\boldsymbol{\\alpha} = (6, 8, 10)$).}",
  "\\label{tab:triv_moments}",
  "\\begin{tabular}{cccccc}",
  "\\toprule",
  "$\\alpha_0$ & $\\hat{\\rho}_{12}$ & \\multicolumn{2}{c}{$\\mu_{1,1,1}$} & \\multicolumn{2}{c}{$\\mu_{2,1,1}$} \\\\",
  "\\cmidrule(lr){3-4} \\cmidrule(lr){5-6}",
  " & & Th. & Emp. & Th. & Emp. \\\\",
  "\\midrule",
  rows_3d_tex,
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table}"
)

writeLines(tex_3d, out_file)
cat("Successfully exported Section 4.2 table to:", normalizePath(out_file), "\n")
