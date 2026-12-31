library(conjointGamma)

set.seed(2026)
N <- 1e6

# 1. SIMULATION PARAMETERS (Asymmetric 3-parameter Erlang)

n1 <- 6; n2 <- 9; k <- 3
theta1 <- 2.0; theta2 <- 1.0
mu1 <- 1.0; mu2 <- 0.0

sim_data <- rgamma_biv_erlang(N, n1 = n1, n2 = n2, k = k,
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

th_G1 <- c(Mean = mu1 + n1 * theta1, Variance = n1 * theta1^2,
           Skewness = 2 / sqrt(n1), ExcessKurtosis = 6 / n1)
th_G2 <- c(Mean = mu2 + n2 * theta2, Variance = n2 * theta2^2,
           Skewness = 2 / sqrt(n2), ExcessKurtosis = 6 / n2)

emp_G1 <- calc_emp_moments(G1)
emp_G2 <- calc_emp_moments(G2)
R_hat  <- cor(sim_data)
rho_th <- k / sqrt(n1 * n2)

# 3. EXPORT TO 'inst/output/Example_2_1_Table_1.tex'

out_dir <- file.path("inst", "output")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
out_file <- file.path(out_dir, "Example_2_1_Table_1.tex")

stat_labels <- c("Mean ($\\mu_j$)", "Variance ($\\sigma_j^2$)", "Skewness", "Excess Kurtosis")
moment_rows <- sapply(1:4, function(i) {
  sprintf("%-24s & %.4f & %.4f & %.4f & %.4f \\\\",
          stat_labels[i], th_G1[i], emp_G1[i], th_G2[i], emp_G2[i])
})

tex_lines <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  "\\small",
  "\\caption{Theoretical and empirical marginal moments alongside the sample correlation matrix $\\widehat{\\mathbf{R}}$ of $(G_1, G_2)^\\top$ for $n_1 = 6, n_2 = 9, k = 3$ ($\\rho = 1/\\sqrt{6} \\approx 0.4082$), and $N = 10^6$ replications.}",
  "\\label{tab:ex21_erlang}",
  "\\begin{tabular}{lcccc}",
  "\\toprule",
  "Statistic & Theoretical $G_1$ & Empirical $G_1$ & Theoretical $G_2$ & Empirical $G_2$ \\\\",
  "\\midrule",
  moment_rows,
  "\\midrule",
  sprintf("\\multicolumn{5}{l}{\\emph{Sample Correlation Matrix $\\widehat{\\mathbf{R}}$ (Theoretical off-diagonal: %.4f)}} \\\\", rho_th),
  "\\midrule",
  sprintf("$G_1$ & -- & %.4f & -- & %.4f \\\\", R_hat[1, 1], R_hat[1, 2]),
  sprintf("$G_2$ & -- & %.4f & -- & %.4f \\\\", R_hat[2, 1], R_hat[2, 2]),
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table}"
)

writeLines(tex_lines, out_file)
cat("Successfully exported Example 2.1 table to:", normalizePath(out_file), "\n")
