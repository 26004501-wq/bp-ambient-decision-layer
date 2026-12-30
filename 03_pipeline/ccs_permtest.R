# P2d: permutation test for the cell-type difference in mean CCS (correctorCheck extension)
# H0: mean CCS(fibroblast) = mean CCS(keratinocyte) within a cohort.
# Permutation: randomly reassign cell-type labels over the pooled raw-significant genes
# (preserving the number of genes per cell type), B = 10,000.
suppressPackageStartupMessages({library(data.table)})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab <- file.path(root, "05_report/tables")
src <- file.path(root, "03_pipeline/correctorCheck/R")
say <- function(..., sep = " ") cat("[p2d]", format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = sep)

ccs <- fread(file.path(tab, "TableS61_ccs_per_gene.csv"))
set.seed(42)
B <- 10000
res <- list()
for (coh in unique(ccs$cohort)) {
  d <- ccs[cohort == coh]
  fib <- d[celltype %in% c("Fibroblast1", "fibroblast")]
  ker <- d[celltype %in% c("Keratinocyte1", "keratinocyte")]
  if (nrow(fib) < 5 || nrow(ker) < 5) next
  obs <- mean(fib$CCS) - mean(ker$CCS)
  n_f <- nrow(fib); n_k <- nrow(ker)
  pool <- c(fib$CCS, ker$CCS)
  diffs <- numeric(B)
  for (b in seq_len(B)) {
    idx <- sample.int(length(pool))
    diffs[b] <- mean(pool[idx[seq_len(n_f)]]) - mean(pool[idx[(n_f + 1):length(pool)]])
  }
  p_two <- (1 + sum(abs(diffs) >= abs(obs))) / (B + 1)
  res[[length(res) + 1]] <- data.table(
    cohort = coh, n_fib = n_f, n_ker = n_k,
    mean_ccs_fib = round(mean(fib$CCS), 4), mean_ccs_ker = round(mean(ker$CCS), 4),
    diff = round(obs, 4), perm_p = round(p_two, 4), n_permutations = B,
    statistic = "mean_ccs_difference", alternative = "two-sided", seed = 42,
    method = "label permutation over pooled raw-significant genes (group sizes preserved); two-sided p=(1+#{|perm|>=|obs|})/(B+1); test_ccs_diff() in correctorCheck v0.1.0")
  say(coh, ": mean CCS fib=", round(mean(fib$CCS), 4), " ker=", round(mean(ker$CCS), 4),
      " diff=", round(obs, 4), " perm_p=", round(p_two, 4), sep = "")
}
out <- rbindlist(res)
fwrite(out, file.path(tab, "TableS64_ccs_permutation_tests.csv"))
# also register test_ccs_diff as a correctorCheck function (package extension)
fn <- c("# test_ccs_diff.R\n\n#' Permutation test for a cell-type difference in mean CCS\n#'\n#' Pools the raw-significant genes of two cell types within a cohort and\n#' randomly reassigns cell-type labels (preserving group sizes), B times.\n#' @param ccs_a, ccs_b numeric vectors of CCS values for the two cell types.\n#' @param B number of permutations (default 10000).\n#' @return list(obs_diff, perm_p, B).\n#' @export\ntest_ccs_diff <- function(ccs_a, ccs_b, B = 10000) {\n  set.seed(42)\n  obs <- mean(ccs_a) - mean(ccs_b)\n  n_a <- length(ccs_a); pool <- c(ccs_a, ccs_b)\n  diffs <- numeric(B)\n  for (b in seq_len(B)) {\n    idx <- sample.int(length(pool))\n    diffs[b] <- mean(pool[idx[seq_len(n_a)]]) - mean(pool[idx[(n_a + 1):length(pool)]])\n  }\n  list(obs_diff = obs,\n       perm_p = (1 + sum(abs(diffs) >= abs(obs))) / (B + 1),\n       B = B)\n}\n")
writeLines(fn, file.path(src, "test_ccs_diff.R"))
say("package function test_ccs_diff() registered; DONE")
