# testthat tests for correctorCheck
library(testthat)
pkg_dir <- Sys.getenv("CORRECTORCHECK_DIR",
  "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project/03_pipeline/correctorCheck")
source(file.path(pkg_dir, "R/compute_ccs.R"))
source(file.path(pkg_dir, "R/classify_verdicts.R"))

test_that("compute_ccs handles the two-arm S100A8 pattern", {
  raw <- c(S100A8 = 0.001, CCL26 = 0.001, X = 0.001)
  arms <- list(DecontX = c(S100A8 = 0.9, CCL26 = 0.01, X = 0.01),
               SoupX   = c(S100A8 = 0.01, CCL26 = 0.01, X = NA))
  out <- compute_ccs(raw, arms)
  expect_equal(out[gene == "S100A8", CCS], 0.5)
  expect_equal(out[gene == "S100A8", verdict], "tool-specific")
  expect_equal(out[gene == "CCL26", verdict], "robust")
  # X absent from SoupX universe -> conservatively not retained
  expect_equal(out[gene == "X", CCS], 0.5)
})

test_that("compute_ccs returns empty for no raw-significant genes", {
  out <- compute_ccs(c(A = 0.5), list(DecontX = c(A = 0.9)))
  expect_equal(nrow(out), 0)
})

test_that("summarise_ccs counts verdicts", {
  raw <- c(A = 0.001, B = 0.001, C = 0.001)
  arms <- list(D1 = c(A = 0.01, B = 0.9, C = 0.01),
               D2 = c(A = 0.01, B = 0.9, C = 0.9))
  s <- summarise_ccs(compute_ccs(raw, arms))
  expect_equal(s$n_robust, 1)
  expect_equal(s$n_tool_specific, 1)
  expect_equal(s$n_erased, 1)
})
