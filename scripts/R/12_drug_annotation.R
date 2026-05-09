#!/usr/bin/env Rscript
# 12_drug_annotation.R
# Top hedef listesi için Open Targets (GraphQL), ChEMBL (REST), DGIdb (GraphQL) annotation.
# Python script'leri çağırarak JSON dosyalarını üretir, R'da TSV'ye dönüştürür.

suppressPackageStartupMessages({
  library(data.table)
  library(here)
  library(yaml)
  library(jsonlite)
  library(processx)
})

# TODO: implement (calls scripts/python/opentargets_graphql.py, chembl_client.py, dgidb_client.py)
stop("12_drug_annotation.R: implement after Faz 5.")
