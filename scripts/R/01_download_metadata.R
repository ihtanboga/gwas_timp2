#!/usr/bin/env Rscript
# 01_download_metadata.R
# For each data source, checks landing-page accessibility, dumps headers (when possible),
# and updates `data/metadata/access_log.md`.
#
# NOTE: This script does NOT download bulk files. It only verifies that the links
# are live and writes metadata. File downloads are performed per gene/protein via
# `scripts/python/download_utils.py`.

suppressPackageStartupMessages({
  library(yaml)
  library(here)
  library(glue)
  library(httr)
  library(fs)
})

registry <- read_yaml(here("config", "data_registry.yml"))
out_dir <- here("data", "metadata")
dir_create(out_dir)
log_file <- file.path(out_dir, "access_log.md")

check_url <- function(url) {
  if (is.null(url) || !nzchar(url)) return(list(ok = NA, status = NA))
  res <- tryCatch(
    HEAD(url, timeout(15)),
    error = function(e) NULL
  )
  if (is.null(res)) {
    res <- tryCatch(GET(url, timeout(15)), error = function(e) NULL)
  }
  if (is.null(res)) return(list(ok = FALSE, status = "no_response"))
  list(ok = status_code(res) < 400, status = status_code(res))
}

lines <- c(
  glue("# Data source access log — {Sys.Date()}"),
  "",
  "| category | dataset_id | url | status |",
  "|----------|------------|-----|--------|"
)

walk_node <- function(node, prefix) {
  out <- character(0)
  for (key in names(node)) {
    item <- node[[key]]
    if (is.list(item)) {
      urls <- item[grepl("url$", names(item))]
      for (uname in names(urls)) {
        u <- urls[[uname]]
        if (is.character(u) && length(u) == 1) {
          chk <- check_url(u)
          status <- if (isTRUE(chk$ok)) glue("OK ({chk$status})") else glue("FAIL ({chk$status})")
          out <- c(out, glue("| {prefix} | {key} | {u} | {status} |"))
        }
      }
    }
  }
  out
}

lines <- c(lines, walk_node(registry$exposures, "exposure"))
lines <- c(lines, walk_node(registry$outcomes, "outcome"))
lines <- c(lines, walk_node(registry$risk_factor_and_safety_outcomes, "risk_factor"))
lines <- c(lines, walk_node(registry$drug_annotation, "drug_annotation"))

writeLines(lines, log_file)
message("Written: ", log_file)
