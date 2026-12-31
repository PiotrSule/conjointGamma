library(conjointGamma)

set.seed(2026)
N <- 1e6

# 1. SIMULATION PARAMETERS (Integer Erlang shapes)

ns_32     <- c(5, 8, 10)
kp_32     <- c(1, 1, 2)
k0_32     <- 1
thetas_32 <- c(1.0, 2.0, 1.5)
mus_32    <- c(0.0, 1.0, 2.0)

sim_32 <- rgamma_triv_erlang(N, ns = ns_32, k_pairs = kp_32, k0 = k0_32,
                             thetas = thetas_32, mus = mus_32)

# 2. THEORETICAL VS EMPIRICAL MOMENTS

calc_emp_moments <- function(x) {
  m  <- mean(x)
  xc <- x - m
  v  <- mean(xc^2)
  sk <- mean(xc^3) / (v^(3/2))
  ek <- mean(xc^4) / (v^2) - 3
  c(Mean = m, Variance = v, Skewness = sk, ExcessKurtosis = ek)
}

th_32 <- sapply(1:3, function(j) {
  c(Mean = mus_32[j] + ns_32[j] * thetas_32[j],
    Variance = ns_32[j] * thetas_32[j]^2,
    Skewness = 2 / sqrt(ns_32[j]),
    ExcessKurtosis = 6 / ns_32[j])
})
emp_32  <- apply(sim_32, 2, calc_emp_moments)
Rhat_32 <- cor(sim_32)

r12_th <- (kp_32[1] + k0_32) / sqrt(ns_32[1] * ns_32[2])
r13_th <- (kp_32[2] + k0_32) / sqrt(ns_32[1] * ns_32[3])
r23_th <- (kp_32[3] + k0_32) / sqrt(ns_32[2] * ns_32[3])

# 3. EXPORT TO 'inst/output/Example_3_2_Table_5.tex'

out_dir <- file.path("inst", "output")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
out_file <- file.path(out_dir, "Example_3_2_Table_5.tex")

stat_labels <- c("Mean ($\\mu_j$)", "Variance ($\\sigma_j^2$)", "Skewness", "Excess Kurtosis")
rows_32 <- sapply(1:4, function(i) {
  sprintf("%-22s & %.4f & %.4f & %.4f & %.4f & %.4f & %.4f \\\\",
          stat_labels[i], th_32[i, 1], emp_32[i, 1], th_32[i, 2], emp_32[i, 2], th_32[i, 3], emp_32[i, 3])
})

tex_32 <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  "\\scriptsize",
  "\\setlength{\\tabcolsep}{4pt}",
  "\\caption{Theoretical (Th.) and empirical (Emp.) marginal moments alongside the sample correlation matrix $\\widehat{\\mathbf{R}}$ under trivariate Method~1 (Erlang) for $\\mathbf{n} = (5, 8, 10)$, $\\mathbf{k}_{\\text{pairs}} = (1, 1, 2)$, $k_0 = 1$, and $N = 10^6$ replications.}",
  "\\label{tab:ex32_triv_erlang}",
  "\\begin{tabular}{lcccccc}",
  "\\toprule",
  "Statistic & Th. $G_1$ & Emp. $G_1$ & Th. $G_2$ & Emp. $G_2$ & Th. $G_3$ & Emp. $G_3$ \\\\",
  "\\midrule",
  rows_32,
  "\\midrule",
  sprintf("\\multicolumn{7}{l}{\\emph{Sample Correlation Matrix $\\widehat{\\mathbf{R}}$ (Targets: $\\rho_{12}=%.4f, \\rho_{13}=%.4f, \\rho_{23}=%.4f$)}} \\\\", r12_th, r13_th, r23_th),
  "\\midrule",
  sprintf("$G_1$ & -- & %.4f & -- & %.4f & -- & %.4f \\\\", Rhat_32[1,1], Rhat_32[1,2], Rhat_32[1,3]),
  sprintf("$G_2$ & -- & %.4f & -- & %.4f & -- & %.4f \\\\", Rhat_32[2,1], Rhat_32[2,2], Rhat_32[2,3]),
  sprintf("$G_3$ & -- & %.4f & -- & %.4f & -- & %.4f \\\\", Rhat_32[3,1], Rhat_32[3,2], Rhat_32[3,3]),
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table}"
)

writeLines(tex_32, out_file)
cat("Successfully exported Example 3.2 table to:", normalizePath(out_file), "\n")
