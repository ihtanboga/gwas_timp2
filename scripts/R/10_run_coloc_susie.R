#!/usr/bin/env Rscript
# 10_run_coloc_susie.R
# coloc.susie for multi-causal variant scenarios.
# Requires an LD matrix (1000G EUR); LD mismatch flag.
# max_causal_variants = 10.

suppressPackageStartupMessages({
  library(coloc)
  library(susieR)
  library(data.table)
  library(arrow)
  library(here)
  library(yaml)
})

# TODO: implement
stop("10_run_coloc_susie.R: implement after 09_run_coloc_abf.")
