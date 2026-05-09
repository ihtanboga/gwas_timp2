#!/usr/bin/env Rscript
# 05_extract_outcome_associations.R
# Instrument SNP'leri için outcome GWAS'tan etki tahminlerini çıkarır.
#
# Akış:
#   1. instruments dosyasını oku.
#   2. Outcome harmonized parquet'ten SNP listesine göre lookup.
#   3. Allele harmonize: TwoSampleMR::harmonise_data().
#   4. Yaz: data/harmonized/<exposure>__<outcome>.parquet

suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
  library(here)
  library(yaml)
  library(TwoSampleMR)
})

# TODO: implement
stop("05_extract_outcome_associations.R: implement after Faz 0.")
