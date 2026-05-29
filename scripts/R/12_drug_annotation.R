#!/usr/bin/env Rscript
# 12_drug_annotation.R
# Open Targets (GraphQL), ChEMBL (REST), DGIdb (GraphQL) annotation for the top target list.
# Produces JSON files by calling the Python scripts, then converts them to TSV in R.

suppressPackageStartupMessages({
  library(data.table)
  library(here)
  library(yaml)
  library(jsonlite)
  library(processx)
})

# TODO: implement (calls scripts/python/opentargets_graphql.py, chembl_client.py, dgidb_client.py)
stop("12_drug_annotation.R: implement after Phase 5.")
