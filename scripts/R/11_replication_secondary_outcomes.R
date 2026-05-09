#!/usr/bin/env Rscript
# 11_replication_secondary_outcomes.R
# Tier 1/2 adaylar için:
#   - CAD 2015 non-UKB sensitivity (sample overlap kontrolü)
#   - FinnGen R12 CAD/MI/CHD replication
#   - deCODE pQTL replication (cross-platform)
#   - eQTLGen / GTEx eQTL support
#   - HF (HERMES UKB-minus + 2025), AF (HRC 2018), GIGASTROKE alt tipleri
#   - UKB Cardiac MRI LV traits (mekanizma)
#   - GLGC lipidler, UKB+ICBP BP (mediator/safety)

suppressPackageStartupMessages({
  library(data.table)
  library(TwoSampleMR)
  library(here)
  library(yaml)
  library(arrow)
})

# TODO: implement
stop("11_replication_secondary_outcomes.R: implement after Faz 3.")
