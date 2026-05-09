library(testthat)

# Bu testler 04_harmonize_sumstats.R'da implement edilecek `harmonise_alleles()`
# fonksiyonu için çalışır. İskelet — gerçek implementasyon Faz 1'de.

test_that("palindromic AT/CG without EAF is removed", {
  skip("implement after 04_harmonize_sumstats")
})

test_that("palindromic with intermediate MAF (0.42-0.58) is removed", {
  skip("implement after 04_harmonize_sumstats")
})

test_that("OR is converted to log(OR)", {
  skip("implement after 04_harmonize_sumstats")
})

test_that("variant_id format chr:pos:ea:oa is canonical", {
  skip("implement after 04_harmonize_sumstats")
})

test_that("HLA region variants are flagged not removed", {
  skip("implement after 04_harmonize_sumstats")
})
