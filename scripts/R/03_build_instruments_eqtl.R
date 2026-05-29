#!/usr/bin/env Rscript
# 03_build_instruments_eqtl.R
# cis-eQTL instrument construction for eQTLGen Phase I (whole blood) and GTEx v8 (cardiovascular tissues).
#
# Workflow:
#   1. Read the eQTLGen cis-eQTL summary
#   2. Z-score → beta/SE conversion (eQTLGen: SE ≈ 1/sqrt(2 * MAF * (1-MAF) * N), approximate)
#   3. Read GTEx v8 single-tissue cis-eQTL all-pairs per tissue
#   4. Tissue priority: Heart_Left_Ventricle, Heart_Atrial_Appendage, Artery_*, Liver, Adipose, Whole_Blood
#   5. cis window + p threshold + clump + F-statistic (same as 02)
#   6. Write: data/instruments/eqtlgen_phase1_cis.parquet, data/instruments/gtex_v8_<tissue>.parquet

suppressPackageStartupMessages({
  library(data.table)
  library(yaml)
  library(here)
  library(arrow)
  library(glue)
})

# TODO: implement
stop("03_build_instruments_eqtl.R: implement after Phase 1 pilot.")
