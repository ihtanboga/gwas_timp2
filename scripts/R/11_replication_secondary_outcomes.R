#!/usr/bin/env Rscript
# 11_replication_secondary_outcomes.R
# For Tier 1/2 candidates:
#   - CAD 2015 non-UKB sensitivity (sample overlap check)
#   - FinnGen R12 CAD/MI/CHD replication
#   - deCODE pQTL replication (cross-platform)
#   - eQTLGen / GTEx eQTL support
#   - HF (HERMES UKB-minus + 2025), AF (HRC 2018), GIGASTROKE subtypes
#   - UKB Cardiac MRI LV traits (mechanism)
#   - GLGC lipids, UKB+ICBP BP (mediator/safety)

suppressPackageStartupMessages({
  library(data.table)
  library(TwoSampleMR)
  library(here)
  library(yaml)
  library(arrow)
})

# TODO: implement
stop("11_replication_secondary_outcomes.R: implement after Phase 3.")
