#!/usr/bin/env Rscript
# 03_build_instruments_eqtl.R
# eQTLGen Phase I (whole blood) ve GTEx v8 (kardiyo dokular) için cis-eQTL instrument inşası.
#
# Akış:
#   1. eQTLGen cis-eQTL summary oku
#   2. Z-score → beta/SE çevrimi (eQTLGen: SE ≈ 1/sqrt(2 * MAF * (1-MAF) * N) yaklaşık)
#   3. GTEx v8 tissue başına single-tissue cis-eQTL all-pairs oku
#   4. Tissue önceliği: Heart_Left_Ventricle, Heart_Atrial_Appendage, Artery_*, Liver, Adipose, Whole_Blood
#   5. cis pencere + p eşiği + clump + F-statistic (02 ile aynı)
#   6. Yaz: data/instruments/eqtlgen_phase1_cis.parquet, data/instruments/gtex_v8_<tissue>.parquet

suppressPackageStartupMessages({
  library(data.table)
  library(yaml)
  library(here)
  library(arrow)
  library(glue)
})

# TODO: implement
stop("03_build_instruments_eqtl.R: implement after Faz 1 pilot.")
