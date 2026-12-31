library(conjointGamma)

set.seed(2026)
N <- 1e6

# 1. SIMULATION PARAMETERS (Non-integer shapes, alpha0 = 1.5)

alphas_31 <- c(3.5, 5.0, 7.5)
thetas_31 <- c(2.0, 1.5, 1.0)
mus_31    <- c(1.0, 0.0, -0.5)
R_31      <- matrix(c(1.00, 0.45, 0.35,
                      0.45, 1.00, 0.50,
                      0.35, 0.50, 1.00), nrow = 3, byrow = TRUE)

sim_31 <- rgamma_triv(N, alphas = alphas_31, R = R_31, alpha0 = 1.5,
                      thetas = thetas_31, mus = mus_31)

# 2. THEORETICAL VS EMPIRICAL MOMENTS

calc_emp_moments <- function(x) {
  m  <- mean(x)
  xc <- x - m
  v  <- mean(xc^2)
  sk <- mean(xc^3) / (v^(3/2))
  ek <- mean(xc^4) / (v^2) - 3
  c(Mean = m, Variance = v, Skewness = sk, ExcessKurtosis = ek)
}

th_31 <- sapply(1:3, function(j) {
  c(Mean = mus_31[j] + alphas_31[j] * thetas_31[j],
    Variance = alphas_31[j] * thetas_31[j]^2,
    Skewness = 2 / sqrt(alphas_31[j]),
    ExcessKurtosis = 6 / alphas_31[j])
})
emp_31  <- apply(sim_31, 2, calc_emp_moments)
Rhat_31 <- cor(sim_31)

# 3. EXPORT TO 'inst/output/Example_3_1_Table_4.tex'

out_dir <- file.path("inst", "output")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
out_file <- file.path(out_dir, "Example_3_1_Table_4.tex")

stat_labels <- c("Mean ($\\mu_j$)", "Variance ($\\sigma_j^2$)", "Skewness", "Excess Kurtosis")
rows_31 <- sapply(1:4, function(i) {
  sprintf("%-22s & %.4f & %.4f & %.4f & %.4f & %.4f & %.4f \\\\",
          stat_labels[i], th_31[i, 1], emp_31[i, 1], th_31[i, 2], emp_31[i, 2], th_31[i, 3], emp_31[i, 3])
})

tex_31 <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  "\\scriptsize",
  "\\setlength{\\tabcolsep}{4pt}",
  "\\caption{Theoretical (Th.) and empirical (Emp.) marginal moments alongside the sample correlation matrix $\\widehat{\\mathbf{R}}$ under trivariate Method~2 for $\\boldsymbol{\\alpha} = (3.5, 5.0, 7.5)$, $\\alpha_0 = 1.5$, and $N = 10^6$ replications.}",
  "\\label{tab:ex31_triv}",
  "\\begin{tabular}{lcccccc}",
  "\\toprule",
  "Statistic & Th. $G_1$ & Emp. $G_1$ & Th. $G_2$ & Emp. $G_2$ & Th. $G_3$ & Emp. $G_3$ \\\\",
  "\\midrule",
  rows_31,
  "\\midrule",
  "\\multicolumn{7}{l}{\\emph{Sample Correlation Matrix $\\widehat{\\mathbf{R}}$ (Targets: $\\rho_{12}=0.4500, \\rho_{13}=0.3500, \\rho_{23}=0.5000$)}} \\\\",
  "\\midrule",
  sprintf("$G_1$ & -- & %.4f & -- & %.4f & -- & %.4f \\\\", Rhat_31[1,1], Rhat_31[1,2], Rhat_31[1,3]),
  sprintf("$G_2$ & -- & %.4f & -- & %.4f & -- & %.4f \\\\", Rhat_31[2,1], Rhat_31[2,2], Rhat_31[2,3]),
  sprintf("$G_3$ & -- & %.4f & -- & %.4f & -- & %.4f \\\\", Rhat_31[3,1], Rhat_31[3,2], Rhat_31[3,3]),
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table}"
)

writeLines(tex_31, out_file)
cat("Successfully exported Example 3.1 table to:", normalizePath(out_file), "\n")
