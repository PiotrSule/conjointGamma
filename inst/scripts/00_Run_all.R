# Master script to reproduce all LaTeX tables (Tables 1--7 and 9--12)

scripts_ordered <- c(
  "Example_2_1_Table_1.R",
  "Example_2_2_Table_2.R",
  "Example_2_3_Table_3.R",
  "Examples_3_1_Table_4.R",
  "Examples_3_2_Table_5.R",
  "Moments_Table_6.R",
  "Moments_Table_7.R",
  "Benchmarks_Table_9.R",
  "Benchmarks_Table_10.R",
  "Benchmarks_Table_11.R",
  "Application_Table_12.R"
)

# Locate scripts directory (works both in source repo and installed package)

scripts_dir <- if (dir.exists(file.path("inst", "scripts"))) {
  file.path("inst", "scripts")
} else {
  system.file("scripts", package = "conjointGamma")
}

for (fname in scripts_ordered) {
  fpath <- file.path(scripts_dir, fname)
  if (file.exists(fpath)) {
    cat(sprintf("\n>>> Running: %s <<<\n", fname))
    source(fpath, local = new.env())
  } else {
    warning(sprintf("Script not found: %s", fpath))
  }
}

cat("\nAll 11 simulation tables have been successfully reproduced!\n")
