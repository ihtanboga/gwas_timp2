#!/usr/bin/env Rscript
# 00_setup.R — project environment + package check
# Run: Rscript scripts/R/00_setup.R

suppressPackageStartupMessages({
  if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv", repos = "https://cloud.r-project.org")
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos = "https://cloud.r-project.org")
})

cran_pkgs <- c(
  "data.table", "dplyr", "tidyr", "readr", "stringr", "purrr", "tibble",
  "arrow", "yaml", "glue", "fs", "here", "optparse",
  "ggplot2", "cowplot", "patchwork",
  "rmarkdown", "knitr", "DT", "testthat",
  "remotes"
)

bioc_pkgs <- c(
  "MungeSumstats", "rtracklayer", "GenomicRanges",
  "biomaRt", "AnnotationDbi", "org.Hs.eg.db"
)

github_pkgs <- list(
  "MRCIEU/TwoSampleMR" = "TwoSampleMR",
  "MRCIEU/ieugwasr"    = "ieugwasr",
  "MRCIEU/gwasglue"    = "gwasglue",
  "rondolab/MR-PRESSO" = "MRPRESSO",
  "chr1swallace/coloc" = "coloc",
  "stephenslab/susieR" = "susieR",
  "boxiangliu/locuscomparer" = "locuscomparer"
)

install_if_missing_cran <- function(pkgs) {
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) install.packages(miss, repos = "https://cloud.r-project.org")
}
install_if_missing_bioc <- function(pkgs) {
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) BiocManager::install(miss, update = FALSE, ask = FALSE)
}
install_if_missing_gh <- function(map) {
  for (repo in names(map)) {
    pkg <- map[[repo]]
    if (!requireNamespace(pkg, quietly = TRUE)) {
      remotes::install_github(repo, upgrade = "never")
    }
  }
}

install_if_missing_cran(cran_pkgs)
install_if_missing_bioc(bioc_pkgs)
install_if_missing_gh(github_pkgs)

opengwas_jwt <- Sys.getenv("OPENGWAS_JWT", unset = NA)
if (is.na(opengwas_jwt) || opengwas_jwt == "") {
  message("WARNING: OPENGWAS_JWT environment variable is empty. ieugwasr calls will be rate-limited.")
} else {
  message("OPENGWAS_JWT found (length = ", nchar(opengwas_jwt), ").")
}

cfg <- yaml::read_yaml(here::here("config", "data_registry.yml"))
params <- yaml::read_yaml(here::here("config", "analysis_params.yml"))
message("Registry loaded: ", length(cfg$exposures), " exposures, ", length(cfg$outcomes), " outcomes.")
message("Setup complete.")
