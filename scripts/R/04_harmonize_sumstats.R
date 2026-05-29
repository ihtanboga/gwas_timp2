#!/usr/bin/env Rscript
# 04_harmonize_sumstats.R
# Harmonizes sumstats files to the project standard.
# Rules: plan.md §7 + config/analysis_params.yml/harmonization

# To do:
#   1. Read header, map with column_maps.yml.
#   2. Autosome filter.
#   3. Allele check: drop A/T-C/G palindromic variants if EAF is missing or between 0.42-0.58.
#   4. OR -> log(OR) conversion.
#   5. Flag "manual review" if build is ambiguous.
#   6. variant_id = chr:pos:effect_allele:other_allele (alleles alphabetically sorted). Keep rsID.
#   7. Flag HLA + ABO region.
#   8. Write: data/harmonized/<dataset_id>.parquet

suppressPackageStartupMessages({
  library(data.table)
  library(yaml)
  library(here)
  library(arrow)
  library(glue)
  library(MungeSumstats)
})

# TODO: implement
stop("04_harmonize_sumstats.R: implement after Phase 0.")
