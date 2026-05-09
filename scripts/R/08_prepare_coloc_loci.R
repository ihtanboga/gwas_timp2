#!/usr/bin/env Rscript
# 08_prepare_coloc_loci.R
# Shortlist (q<0.10 + pozitif kontrol + manual) hedeflerin lead cis-pQTL'i etrafında
# ±1 Mb pencere oluşturur, hem exposure hem CAD outcome için region sumstats çeker.
#
# Çıktı: data/loci/<gene>__<exposure>__<outcome>__region.parquet
# Required columns: snp, chr, pos, ea, oa, beta, varbeta or se, p, eaf/maf, N, type, s

suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
  library(here)
  library(yaml)
})

# TODO: implement
stop("08_prepare_coloc_loci.R: implement after Faz 2.")
