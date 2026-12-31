library(conjointGamma)

set.seed(2026)
N <- 1e6

# 1. SIMULATION PARAMETERS (Asymmetric non-integer 3-parameter Gamma)

alpha1 <- 2.5; alpha2 <- 7.5
rho_target <- 0.45 # Note: rho_max = sqrt(2.5 / 7.5) = 1/sqrt(3) ~ 0.5774
theta1 <- 1.5; theta2 <- 2.0
mu1 <- 0.5; mu2 <- -1.0

sim_data <- rgamma_biv(N, alpha1 = alpha1, alpha2 = alpha2, rho = rho_target,
                       theta1 = theta1, theta2 = theta2,
                       mu1 = mu1, mu2 = mu2)
G1 <- sim_data[, 1]
G2 <- sim_data[, 2]

# 2. THEORETICAL VS EMPIRICAL MOMENTS

calc_emp_moments <- function(x) {
  m  <- mean(x)
  xc <- x - m
  v  <- mean(xc^2)
  sk <- mean(xc^3) / (v^(3/2))
  ek <- mean(xc^4) / (v^2) - 3
  c(Mean = m, Variance = v, Skewness = sk, ExcessKurtosis = ek)
}

th_G1 <- c(Mean = mu1 + alpha1 * theta1, Variance = alpha1 * theta1^2,
           Skewness = 2 / sqrt(alpha1), ExcessKurtosis = 6 / alpha1)
th_G2 <- c(Mean = mu2 + alpha2 * theta2, Variance = alpha2 * theta2^2,
           Skewness = 2 / sqrt(alpha2), ExcessKurtosis = 6 / alpha2)

emp_G1 <- calc_emp_moments(G1)
emp_G2 <- calc_emp_moments(G2)
R_hat  <- cor(sim_data)

# 3. EXPORT TO 'inst/output/Example_2_2_Table_2.tex'

out_dir <- file.path("inst", "output")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
out_file <- file.path(out_dir, "Example_2_2_Table_2.tex")

stat_labels <- c("Mean ($\\mu_j$)", "Variance ($\\sigma_j^2$)", "Skewness", "Excess Kurtosis")
moment_rows <- sapply(1:4, function(i) {
  sprintf("%-24s & %.4f & %.4f & %.4f & %.4f \\\\",
          stat_labels[i], th_G1[i], emp_G1[i], th_G2[i], emp_G2[i])
})

tex_lines <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  "\\small",
  "\\caption{Theoretical and empirical marginal moments alongside the sample correlation matrix $\\widehat{\\mathbf{R}}$ of $(G_1, G_2)^\\top$ under Method~2 for $\\alpha_1 = 2.5, \\alpha_2 = 7.5, \\rho = 0.45$, and $N = 10^6$ replications.}",
  "\\label{tab:ex22_conjoint}",
  "\\begin{tabular}{lcccc}",
  "\\toprule",
  "Statistic & Theoretical $G_1$ & Empirical $G_1$ & Theoretical $G_2$ & Empirical $G_2$ \\\\",
  "\\midrule",
  moment_rows,
  "\\midrule",
  sprintf("\\multicolumn{5}{l}{\\emph{Sample Correlation Matrix $\\widehat{\\mathbf{R}}$ (Theoretical off-diagonal: %.4f)}} \\\\", rho_target),
  "\\midrule",
  sprintf("$G_1$ & -- & %.4f & -- & %.4f \\\\", R_hat[1, 1], R_hat[1, 2]),
  sprintf("$G_2$ & -- & %.4f & -- & %.4f \\\\", R_hat[2, 1], R_hat[2, 2]),
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table}"
)

writeLines(tex_lines, out_file)
cat("Successfully exported Example 2.2 table to:", normalizePath(out_file), "\n")
