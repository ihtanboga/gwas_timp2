library(testthat)
library(yaml)

cmap <- read_yaml(here::here("config", "column_maps.yml"))

test_that("standard_columns key is non-empty", {
  expect_gt(length(cmap$standard_columns), 0)
})

test_that("each source mapping references only documented standard columns", {
  std_cols <- names(cmap$standard_columns)
  for (src in names(cmap$source_mappings)) {
    rts <- cmap$source_mappings[[src]]$raw_to_standard
    if (is.null(rts)) next
    target_cols <- unique(unlist(rts))
    # allow internal helpers like p_log10, zscore that aren't in standard
    extra_allowed <- c("p_log10", "zscore", "tss_distance", "ensembl_gene_id", "gene_symbol")
    not_known <- setdiff(target_cols, c(std_cols, extra_allowed))
    expect_equal(not_known, character(0),
                 info = paste("source", src, "maps to unknown standard col:",
                              paste(not_known, collapse = ", ")))
  }
})

test_that("ukbppp_pqtl mapping has core fields", {
  m <- cmap$source_mappings$ukbppp_pqtl$raw_to_standard
  expect_true("variant_id" %in% unname(unlist(m)))
  expect_true("chromosome" %in% unname(unlist(m)))
  expect_true("position" %in% unname(unlist(m)))
  expect_true("effect_allele" %in% unname(unlist(m)))
  expect_true("other_allele" %in% unname(unlist(m)))
})
