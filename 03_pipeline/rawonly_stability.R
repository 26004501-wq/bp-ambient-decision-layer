# Top-journal path: CONVENTION AUDIT recompute -- raw-only denominator everywhere.
#
# Audit finding (2026-12-07): TableS30/qc2_full computed full-cohort stability
# after an INNER JOIN of raw and corrected DE tables, so the published
# "raw-significant" counts (797/2,693) are intersection denominators, while the
# manuscript's declared convention (and the discovery-subset primary numbers,
# TableS54: 22/60) is raw-only with absent-from-universe = not retained.
# Under the declared convention the full-cohort point estimates are:
#   Fibroblast  724/806  = 89.8%  (published 724/797  = 90.8%, intersection)
#   Keratinocyte 2,506/2,889 = 86.7% (published 2,506/2,693 = 93.1%, intersection)
# This script recomputes TableS30 (point estimates, from the published
# TableS28/S29 -- no DESeq2 rerun needed) and TablesS33/S34/S35 (bootstrap,
# permutation, LOSO) under the raw-only convention. Superseded files are
# retained with the _v20261207_intersection_previous suffix.
# rho remains computed on the intersection of tested genes (published
# convention, unchanged: 0.977/0.973).

suppressPackageStartupMessages({
  library(DESeq2); library(data.table); library(Matrix); library(parallel)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab  <- file.path(root, "05_report/tables")
say <- function(..., sep = " ") cat("[rawonly]", format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = sep)
set.seed(42)
B <- 200L; P <- 200L; NW <- 6L

## supersede the intersection-era tables --------------------------------------
for (f in c("TableS30_DE_stability_full.csv", "TableS33_bootstrap_ci.csv",
            "TableS34_permutation.csv", "TableS35_LOSO.csv")) {
  src <- file.path(tab, f); dst <- file.path(tab, sub("\\.csv$", "_v20261207_intersection_previous.csv", f))
  if (file.exists(src) && !file.exists(dst)) file.rename(src, dst)
}

mats <- readRDS(file.path(root, "04_results/full_cohort/qc2/pseudobulk_matrices.rds"))
pb <- mats$pb; pb_dec <- mats$pb_dec; rm(mats); gc(FALSE)
qm <- fread(file.path(tab, "TableS27_cell_metadata_qc_full.csv"))
s28 <- fread(file.path(tab, "TableS28_DE_raw_full.csv"))
s29 <- fread(file.path(tab, "TableS29_DE_decont_full.csv"))

ctypes <- c("Keratinocyte", "Fibroblast")
pd_by_ct <- lapply(ctypes, function(ct) {
  d <- unique(qm[compartment == "skin" & celltype == ct,
                 .(sample_id, patient_id, group)])
  d <- d[group %in% c("BP", "HC")]
  d$key <- paste(d$sample_id, ct, sep = "|")
  d[order(d$group, d$sample_id)]
})
names(pd_by_ct) <- ctypes

## ---- TableS30 point estimates straight from the published tables ------------
rows <- list()
for (ct in ctypes) {
  a <- s28[celltype == ct]; b <- s29[celltype == ct]
  sig <- a[!is.na(padj) & padj < 0.05]
  m <- merge(sig[, .(gene)], b[, .(gene, padj_dec = padj)], by = "gene", all.x = TRUE)
  retained <- sum(!is.na(m$padj_dec) & m$padj_dec < 0.05)
  mm <- merge(a[, .(gene, lfc = log2FoldChange)], b[, .(gene, lfc2 = log2FoldChange)], by = "gene")
  rho <- cor(mm$lfc, mm$lfc2, method = "spearman", use = "complete.obs")
  rows[[ct]] <- data.frame(celltype = ct, n_genes = nrow(mm), spearman_rho = rho,
                           n_sig_raw = nrow(sig), n_still_sig = retained,
                           frac_still_sig = retained / nrow(sig),
                           n_raw_universe = nrow(a),
                           denominator = "raw-only (>=10-count universes; absent = not retained)")
}
s30 <- rbindlist(rows)
fwrite(s30, file.path(tab, "TableS30_DE_stability_full.csv"))
say("TableS30 (raw-only):\n", paste(capture.output(print(s30)), collapse = "\n"), sep = "")

## ---- bootstrap / permutation / LOSO under the raw-only convention -----------
de_one <- function(m, pd, ibp, ihc, ct) {
  key <- paste(pd$sample_id, ct, sep = "|")
  cols <- c(key[ihc], key[ibp])
  mm <- as.matrix(m[, cols, drop = FALSE])
  mm <- mm[Matrix::rowSums(mm) >= 10, , drop = FALSE]
  if (ncol(mm) < 4) return(NULL)
  dd <- data.frame(group = factor(c(rep("HC", length(ihc)), rep("BP", length(ibp))),
                                  levels = c("HC", "BP")))
  dds <- DESeqDataSetFromMatrix(round(mm), dd, design = ~ group)
  dds <- suppressWarnings(suppressMessages(DESeq(dds, quiet = TRUE)))
  rr <- suppressMessages(results(dds, contrast = c("group", "BP", "HC")))
  data.frame(gene = rownames(rr), lfc = as.numeric(rr$log2FoldChange),
             padj = as.numeric(rr$padj))
}
stability_for <- function(ibp, ihc, ct) {
  a <- de_one(pb, pd_by_ct[[ct]], ibp, ihc, ct)
  b <- de_one(pb_dec, pd_by_ct[[ct]], ibp, ihc, ct)
  if (is.null(a) || is.null(b)) return(c(rho = NA, retention = NA, n_sig = NA))
  z <- merge(a[, c("gene", "lfc", "padj")], b[, c("gene", "lfc")],
             by = "gene", suffixes = c("_raw", "_dec"))
  rho <- cor(z$lfc_raw, z$lfc_dec, method = "spearman", use = "complete.obs")
  sig <- a[!is.na(a$padj) & a$padj < 0.05, ]              # raw-only denominator
  bmap <- setNames(b$padj, b$gene)
  pdec <- bmap[sig$gene]                                   # absent -> NA -> not retained
  ret <- mean(!is.na(pdec) & pdec < 0.05)
  c(rho = rho, retention = ret, n_sig = nrow(sig))
}

cl <- makeCluster(NW)
clusterSetRNGStream(cl, iseed = 42)
invisible(clusterEvalQ(cl, suppressPackageStartupMessages({ library(DESeq2); library(Matrix) })))
clusterExport(cl, c("pb", "pb_dec", "pd_by_ct", "ctypes", "de_one", "stability_for"))
say("cluster ready:", NW, "workers", sep = " ")

boot <- list()
for (ct in ctypes) {
  nbp <- sum(pd_by_ct[[ct]]$group == "BP"); nhc <- sum(pd_by_ct[[ct]]$group == "HC")
  idxbp <- which(pd_by_ct[[ct]]$group == "BP"); idxhc <- which(pd_by_ct[[ct]]$group == "HC")
  clusterExport(cl, c("idxbp", "idxhc", "nbp", "nhc", "ct"), envir = environment())
  r <- matrix(NA_real_, B, 3, dimnames = list(NULL, c("rho", "retention", "n_sig")))
  CH <- 25L
  for (b0 in seq(1, B, by = CH)) {
    b_end <- min(b0 + CH - 1, B)
    idx <- b0:b_end
    res <- parSapply(cl, idx, function(b)
      stability_for(sample(idxbp, nbp, replace = TRUE),
                    sample(idxhc, nhc, replace = TRUE), ct))
    r[idx, ] <- t(res)
  }
  boot[[ct]] <- r
  say(ct, " bootstrap done", sep = "")
}
ci <- function(x) quantile(x, c(0.025, 0.975), na.rm = TRUE)
boot_tab <- rbindlist(lapply(ctypes, function(ct) {
  r <- boot[[ct]]
  data.frame(celltype = ct, metric = c("spearman_rho", "significance_retention"),
             point = c(median(r[, "rho"], na.rm = TRUE), median(r[, "retention"], na.rm = TRUE)),
             ci_low = c(ci(r[, "rho"])[1], ci(r[, "retention"])[1]),
             ci_high = c(ci(r[, "rho"])[2], ci(r[, "retention"])[2]),
             n_bootstrap = sum(!is.na(r[, "rho"])),
             denominator = "raw-only")
}))
fwrite(boot_tab, file.path(tab, "TableS33_bootstrap_ci.csv"))
say("bootstrap:\n", paste(capture.output(print(boot_tab)), collapse = "\n"), sep = "")

obs <- c(ker = median(boot[["Keratinocyte"]][, "retention"], na.rm = TRUE),
         fib = median(boot[["Fibroblast"]][, "retention"], na.rm = TRUE))
obs_diff <- obs["ker"] - obs["fib"]
perm_vals <- c()
for (p0 in seq(1, P, by = 25L)) {
  p_end <- min(p0 + 24, P)
  idx <- p0:p_end
  lst <- parLapply(cl, idx, function(p) {
    vals <- c()
    for (ct in ctypes) {
      g <- pd_by_ct[[ct]]$group
      gs <- sample(g)
      vals[ct] <- stability_for(which(gs == "BP"), which(gs == "HC"), ct)["retention"]
    }
    vals
  })
  m <- do.call(rbind, lst)
  perm_vals <- c(perm_vals, m[, "Keratinocyte"] - m[, "Fibroblast"])
}
perm_diff <- perm_vals[seq_len(P)]
perm_p <- (1 + sum(abs(perm_diff) >= abs(obs_diff), na.rm = TRUE)) / (P + 1)
perm_tab <- data.frame(observed_retention_difference = obs_diff,
                       permutation_mean = mean(perm_diff, na.rm = TRUE),
                       permutation_sd = sd(perm_diff, na.rm = TRUE),
                       n_permutations = P, two_sided_p = perm_p,
                       denominator = "raw-only")
fwrite(perm_tab, file.path(tab, "TableS34_permutation.csv"))
say("permutation p=", round(perm_p, 4), sep = "")

loso <- list()
for (ct in ctypes) {
  pd <- pd_by_ct[[ct]]
  ns <- nrow(pd); idx_all <- seq_len(ns)
  clusterExport(cl, c("pd", "idx_all", "ct"), envir = environment())
  lst <- parLapply(cl, idx_all, function(i) {
    keep <- setdiff(idx_all, i)
    stability_for(keep[pd$group[keep] == "BP"], keep[pd$group[keep] == "HC"], ct)
  })
  r <- do.call(rbind, lst)
  loso[[ct]] <- data.frame(celltype = ct, dropped_sample = pd$sample_id,
                           dropped_group = pd$group,
                           rho = r[, "rho"], retention = r[, "retention"],
                           n_sig_raw = as.integer(r[, "n_sig"]))
}
loso_tab <- rbindlist(loso)
fwrite(loso_tab, file.path(tab, "TableS35_LOSO.csv"))
say("LOSO fib retention range:", paste(round(range(loso_tab[celltype == "Fibroblast"]$retention), 3), collapse = "-"),
    " ker:", paste(round(range(loso_tab[celltype == "Keratinocyte"]$retention), 3), collapse = "-"), sep = "")
stopCluster(cl)
say("DONE")
