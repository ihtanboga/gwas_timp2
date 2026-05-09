#!/usr/bin/env Rscript
# 02_build_instruments_pqtl.R
# UKB-PPP cis-pQTL "primary association" tablosundan her protein için
# instrument set inşa eder.
#
# Akış:
#   1. UKB-PPP primary table oku (data/raw/ukbppp/primary_associations.tsv.gz)
#   2. Gene coordinate al (Ensembl/biomaRt veya cached file)
#   3. cis pencere ±500 kb (sensitivity ±1 Mb)
#   4. p < 5e-8 primary, p < 1e-6 relaxed
#   5. EUR LD reference ile clump (r2 < 0.001, kb 10000)
#   6. F-statistic hesapla, F < 10 ise primary'den çıkar
#   7. Yaz: data/instruments/ukbppp_pqtl_primary.parquet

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
              help = "Sadece pozitif kontrol genlerinde çalış"),
  make_option("--threshold", default = "primary",
              help = "primary | relaxed")
)))

params <- read_yaml(here("config", "analysis_params.yml"))
registry <- read_yaml(here("config", "data_registry.yml"))

# TODO: implement steps 1-7
stop("02_build_instruments_pqtl.R: implement after Faz 0 link verification.")
