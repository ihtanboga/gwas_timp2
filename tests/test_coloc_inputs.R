library(testthat)

test_that("coloc input has required fields", {
  required <- c("snp", "chr", "pos", "effect_allele", "other_allele",
                "beta", "se", "p", "MAF", "N", "type")
  # When 08_prepare_coloc_loci.R runs, each region parquet must have these.
  skip("implement after 08_prepare_coloc_loci")
})

test_that("coloc region uses ALL SNPs (not significance-filtered)", {
  skip("implement after 08_prepare_coloc_loci")
})

test_that("coloc.abf priors match params: p1=p2=1e-4, p12=1e-5", {
  cfg <- yaml::read_yaml(here::here("config", "analysis_params.yml"))
  expect_equal(cfg$coloc$coloc_abf$p1, 1e-4)
  expect_equal(cfg$coloc$coloc_abf$p2, 1e-4)
  expect_equal(cfg$coloc$coloc_abf$p12, 1e-5)
})

test_that("locus window is 1000 kb", {
  cfg <- yaml::read_yaml(here::here("config", "analysis_params.yml"))
  expect_equal(cfg$coloc$locus_window_kb, 1000)
})
