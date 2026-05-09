library(testthat)

test_that("F-statistic = beta^2 / se^2 for single SNP", {
  beta <- 0.3
  se <- 0.05
  expected_f <- (beta / se) ^ 2
  expect_equal(expected_f, 36)
})

test_that("F < 10 instruments are flagged", {
  skip("implement after 02_build_instruments_pqtl")
})

test_that("cis window is gene body +/- 500 kb (primary)", {
  skip("implement after 02_build_instruments_pqtl")
})

test_that("clumping uses r2 < 0.001 in primary", {
  skip("implement after 02_build_instruments_pqtl")
})

test_that("trans-pQTLs are excluded from primary instrument set", {
  skip("implement after 02_build_instruments_pqtl")
})
