#!/usr/bin/env Rscript
# 02_build_instruments_pqtl.R
# Builds an instrument set for each protein from the UKB-PPP cis-pQTL
# "primary association" table.
#
# Workflow:
#   1. Read the UKB-PPP primary table (data/raw/ukbppp/primary_associations.tsv.gz)
#   2. Obtain gene coordinates (Ensembl/biomaRt or cached file)
#   3. cis window ±500 kb (sensitivity ±1 Mb)
#   4. p < 5e-8 primary, p < 1e-6 relaxed
#   5. Clump against the EUR LD reference (r2 < 0.001, kb 10000)
#   6. Compute F-statistic, drop from primary if F < 10
#   7. Write: data/instruments/ukbppp_pqtl_primary.parquet

suppressPackageStartupMessages({
  library(data.table)
  library(yaml)
  library(here)
  library(arrow)
  library(glue)
  library(optparse)
})

opts <- parse_args(OptionParser(option_list = list(
  make_option("--pilot", action = "store_true", default = FALSE,
              help = "Run only on positive-control genes"),
  make_option("--threshold", default = "primary",
              help = "primary | relaxed")
)))

params <- read_yaml(here("config", "analysis_params.yml"))
registry <- read_yaml(here("config", "data_registry.yml"))

# TODO: implement steps 1-7
stop("02_build_instruments_pqtl.R: implement after Phase 0 link verification.")
