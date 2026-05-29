#!/usr/bin/env Rscript
options(repos = "https://cloud.r-project.org")
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

needed <- c("dplyr", "plyr", "data.table", "stringr", "glue",
            "jsonlite", "yaml", "R6", "httr", "ggplot2")
miss <- needed[!sapply(needed, requireNamespace, quietly = TRUE)]
if (length(miss)) install.packages(miss)

# TwoSampleMR + ieugwasr from GitHub
if (!requireNamespace("ieugwasr", quietly = TRUE))
  remotes::install_github("MRCIEU/ieugwasr", upgrade = "never")
if (!requireNamespace("TwoSampleMR", quietly = TRUE))
  remotes::install_github("MRCIEU/TwoSampleMR", upgrade = "never")

cat("\n=== Post-installation ===\n")
for (p in c("TwoSampleMR", "ieugwasr", "data.table", "dplyr", "plyr")) {
  cat(sprintf("  %s: %s\n", p, requireNamespace(p, quietly = TRUE)))
}
