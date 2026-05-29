#!/usr/bin/env Rscript
# 06_run_mr.R
# Primary MR: multi-SNP -> IVW random effects; single-SNP -> Wald ratio.
# Reports F_min, F_mean, n_instruments, beta, se, p, OR (95% CI).

suppressPackageStartupMessages({
  library(data.table)
  library(TwoSampleMR)
  library(here)
  library(yaml)
  library(arrow)
})

# TODO: implement
stop("06_run_mr.R: implement after Phase 1.")
