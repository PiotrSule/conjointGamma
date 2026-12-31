library(conjointGamma)

set.seed(2026)
N <- 1e6

a1 <- 4; a2 <- 9
rhos <- c(0.0, 0.2, 0.4, 0.6) # Note: rho_max = min(4, 9) / sqrt(36) = 2/3

res_2d <- do.call(rbind, lapply(rhos, function(rho) {
  a0 <- rho * sqrt(a1 * a2)

  X <- rgamma_biv(N, alpha1 = a1, alpha2 = a2, rho = rho)
  tX1 <- X[, 1] - a1
  tX2 <- X[, 2] - a2

  # Theoretical mixed central moments

  th_m21 <- 2 * a0
  th_m22 <- a1 * a2 + 2 * a0^2 + 6 * a0
  th_m31 <- 3 * a1 * a0 + 6 * a0
  th_m13 <- 3 * a2 * a0 + 6 * a0

  # Empirical mixed central moments

  em_m21 <- mean(tX1^2 * tX2)
  em_m22 <- mean(tX1^2 * tX2^2)
  em_m31 <- mean(tX1^3 * tX2)
  em_m13 <- mean(tX1 * tX2^3)

  data.frame(
    rho = rho,
    th_m21 = th_m21, em_m21 = em_m21,
    th_m22 = th_m22, em_m22 = em_m22,
    th_m31 = th_m31, em_m31 = em_m31,
    th_m13 = th_m13, em_m13 = em_m13
  )
}))

out_dir <- file.path("inst", "output")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
out_file <- file.path(out_dir, "Moments_Table_6.tex")

rows_2d_tex <- sapply(1:nrow(res_2d), function(i) {
  r <- res_2d[i, ]
  sprintf("%.1f & %.2f & %.2f & %.2f & %.2f & %.2f & %.2f & %.2f & %.2f \\\\",
          r$rho, r$th_m21, r$em_m21, r$th_m22, r$em_m22, r$th_m31, r$em_m31, r$th_m13, r$em_m13)
})

tex_2d <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  "\\small",
  "\\caption{Theoretical (Th.) and empirical (Emp., $N = 10^6$) higher-order mixed central moments for standard bivariate gamma vectors with $\\alpha_1 = 4$ and $\\alpha_2 = 9$.}",
  "\\label{tab:biv_moments}",
  "\\begin{tabular}{ccccccccc}",
  "\\toprule",
  "$\\rho$ & \\multicolumn{2}{c}{$\\mu_{2,1}$} & \\multicolumn{2}{c}{$\\mu_{2,2}$} & \\multicolumn{2}{c}{$\\mu_{3,1}$} & \\multicolumn{2}{c}{$\\mu_{1,3}$} \\\\",
  "\\cmidrule(lr){2-3} \\cmidrule(lr){4-5} \\cmidrule(lr){6-7} \\cmidrule(lr){8-9}",
  " & Th. & Emp. & Th. & Emp. & Th. & Emp. & Th. & Emp. \\\\",
  "\\midrule",
  rows_2d_tex,
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table}"
)

writeLines(tex_2d, out_file)
cat("Successfully exported Section 4.1 table to:", normalizePath(out_file), "\n")
