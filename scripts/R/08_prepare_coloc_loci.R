#!/usr/bin/env Rscript
# 08_prepare_coloc_loci.R
# Builds a ±1 Mb window around the lead cis-pQTL of the shortlist
# (q<0.10 + positive control + manual) targets, and pulls region sumstats for
# both the exposure and the CAD outcome.
#
# Output: data/loci/<gene>__<exposure>__<outcome>__region.parquet
# Required columns: snp, chr, pos, ea, oa, beta, varbeta or se, p, eaf/maf, N, type, s

suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
  library(here)
  library(yaml)
})

# TODO: implement
stop("08_prepare_coloc_loci.R: implement after Phase 2.")
