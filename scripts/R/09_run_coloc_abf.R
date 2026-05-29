#!/usr/bin/env Rscript
# 09_run_coloc_abf.R
# coloc.abf primary p1=p2=1e-4, p12=1e-5; sensitivity p12 in {1e-6, 1e-5, 1e-4}.
# Strong: PP.H4>=0.80 and H4/H3>=5. Very strong: PP.H4>=0.90 and H4/H3>=10.

suppressPackageStartupMessages({
  library(coloc)
  library(data.table)
  library(arrow)
  library(here)
  library(yaml)
})

# TODO: implement
stop("09_run_coloc_abf.R: implement after 08_prepare_coloc_loci.")
