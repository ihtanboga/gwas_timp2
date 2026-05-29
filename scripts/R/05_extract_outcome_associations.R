#!/usr/bin/env Rscript
# 05_extract_outcome_associations.R
# Extracts effect estimates from the outcome GWAS for the instrument SNPs.
#
# Workflow:
#   1. Read the instruments file.
#   2. Look up the SNP list in the outcome harmonized parquet.
#   3. Allele harmonization: TwoSampleMR::harmonise_data().
#   4. Write: data/harmonized/<exposure>__<outcome>.parquet

suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
  library(here)
  library(yaml)
  library(TwoSampleMR)
})

# TODO: implement
stop("05_extract_outcome_associations.R: implement after Phase 0.")
