# P0-2: sample-level uncertainty for the DE stability benchmark (PARALLEL version).
# Inputs:  04_results/full_cohort/qc2/pseudobulk_matrices.rds (from qc2_full.R)
#          TableS27_cell_metadata_qc_full.csv
# Outputs: TableS33 (bootstrap CI), TableS34 (permutation), TableS35 (LOSO).
# All resampling is at the SAMPLE level (BP n=5, HC n=8 skin samples).
# Parallelised with parallel::makeCluster (PSOCK, works on Windows).
suppressPackageStartupMessages({library(DESeq2); library(data.table); library(Matrix); library(parallel)})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
qdir <- file.path(root, "04_results/full_cohort/qc2")
tab  <- file.path(root, "05_report/tables")
say <- function(..., sep = " ") cat("[uncert]", format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = sep)
set.seed(42)
B <- 200L     # bootstrap replicates (actual value reported in the manuscript)
P <- 200L     # label-permutation replicates
NW <- 4L      # PSOCK workers

mats <- readRDS(file.path(qdir, "pseudobulk_matrices.rds"))
pb <- mats$pb; pb_dec <- mats$pb_dec; rm(mats); gc(FALSE)
qm <- fread(file.path(tab, "TableS27_cell_metadata_qc_full.csv"))

ctypes <- c("Keratinocyte", "Fibroblast")
pd_by_ct <- lapply(ctypes, function(ct) {
  d <- unique(qm[compartment == "skin" & celltype == ct,
                 .(sample_id, patient_id, group)])
  d <- d[group %in% c("BP", "HC")]
  d$key <- paste(d$sample_id, ct, sep = "|")
  d[order(d$group, d$sample_id)]
})
names(pd_by_ct) <- ctypes
for (ct in ctypes) say(ct, ": BP=", sum(pd_by_ct[[ct]]$group == "BP"),
                       " HC=", sum(pd_by_ct[[ct]]$group == "HC"))

de_one <- function(m, pd, ibp, ihc, ct) {
  key <- paste(pd$sample_id, ct, sep = "|")
  cols <- c(key[ihc], key[ibp])
  mm <- as.matrix(m[, cols, drop = FALSE])
  mm <- mm[Matrix::rowSums(mm) >= 10, , drop = FALSE]   # consistent with manuscript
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
  z <- merge(a[, c("gene", "lfc", "padj")], b[, c("gene", "lfc", "padj")],
             by = "gene", suffixes = c("_raw", "_dec"))
  rho <- cor(z$lfc_raw, z$lfc_dec, method = "spearman", use = "complete.obs")
  sig <- z[!is.na(z$padj_raw) & z$padj_raw < 0.05, ]
  c(rho = rho, retention = if (nrow(sig)) mean(!is.na(sig$padj_dec) & sig$padj_dec < 0.05) else NA,
    n_sig = nrow(sig))
}

## ---- set up PSOCK cluster --------------------------------------------------
cl <- makeCluster(NW)
clusterSetRNGStream(cl, iseed = 42)
invisible(clusterEvalQ(cl, suppressPackageStartupMessages({
  library(DESeq2); library(Matrix)
})))
clusterExport(cl, c("pb", "pb_dec", "pd_by_ct", "ctypes", "de_one", "stability_for"))
say("cluster ready with", NW, "workers; exporting matrices", sep = " ")

## ---- 1. Sample-level bootstrap (chunked for progress reporting) ------------
say("bootstrap start B=", B, sep = "")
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
    say(ct, " bootstrap ", b_end, "/", B, sep = "")
  }
  boot[[ct]] <- r
}

ci <- function(x) quantile(x, c(0.025, 0.975), na.rm = TRUE)
boot_rows <- lapply(ctypes, function(ct) {
  r <- boot[[ct]]
  data.frame(celltype = ct, metric = c("spearman_rho", "significance_retention"),
             point = c(median(r[, "rho"], na.rm = TRUE), median(r[, "retention"], na.rm = TRUE)),
             ci_low = c(ci(r[, "rho"])[1], ci(r[, "retention"])[1]),
             ci_high = c(ci(r[, "rho"])[2], ci(r[, "retention"])[2]),
             n_bootstrap = sum(!is.na(r[, "rho"])))
})
boot_tab <- do.call(rbind, boot_rows)
fwrite(boot_tab, file.path(tab, "TableS33_bootstrap_ci.csv"))
say("bootstrap done:\n", paste(capture.output(print(boot_tab)), collapse = "\n"), sep = "")

## ---- 2. Label permutation: keratinocyte minus fibroblast retention --------
say("permutation start P=", P, sep = "")
obs <- c(ker = median(boot[["Keratinocyte"]][, "retention"], na.rm = TRUE),
         fib = median(boot[["Fibroblast"]][, "retention"], na.rm = TRUE))
obs_diff <- obs["ker"] - obs["fib"]
CH <- 25L
perm_vals <- c()
for (p0 in seq(1, P, by = CH)) {
  p_end <- min(p0 + CH - 1, P)
  idx <- p0:p_end
  lst <- parLapply(cl, idx, function(p) {
    vals <- c()
    for (ct in ctypes) {
      g <- pd_by_ct[[ct]]$group
      gs <- sample(g)
      idxbp <- which(gs == "BP"); idxhc <- which(gs == "HC")
      vals[ct] <- stability_for(idxbp, idxhc, ct)["retention"]
    }
    vals
  })
  m <- do.call(rbind, lst)
  perm_vals <- c(perm_vals, m[, "Keratinocyte"] - m[, "Fibroblast"])
  say("permutation ", p_end, "/", P, sep = "")
}
perm_diff <- perm_vals[seq_len(P)]
perm_p <- (1 + sum(abs(perm_diff) >= abs(obs_diff), na.rm = TRUE)) / (P + 1)
perm_tab <- data.frame(observed_retention_difference = obs_diff,
                       permutation_mean = mean(perm_diff, na.rm = TRUE),
                       permutation_sd = sd(perm_diff, na.rm = TRUE),
                       n_permutations = P,
                       two_sided_p = perm_p)
fwrite(perm_tab, file.path(tab, "TableS34_permutation.csv"))
say("permutation p=", round(perm_p, 4), sep = "")

## ---- 3. Leave-one-sample-out ----------------------------------------------
say("LOSO start")
loso <- list()
idx_all <- 0L  # placeholder; reassigned per cell type below
for (ct in ctypes) {
  pd <- pd_by_ct[[ct]]
  ns <- nrow(pd)
  idx_all <- seq_len(ns)
  clusterExport(cl, c("pd", "idx_all", "ct"), envir = environment())
  lst <- parLapply(cl, idx_all, function(i) {
    keep <- setdiff(idx_all, i)
    ibp <- keep[pd$group[keep] == "BP"]; ihc <- keep[pd$group[keep] == "HC"]
    stability_for(ibp, ihc, ct)
  })
  r <- do.call(rbind, lst)
  rownames(r) <- pd$sample_id
  colnames(r) <- c("rho", "retention", "n_sig")
  r <- cbind(r, dropped_group = as.numeric(pd$group == "BP"))
  loso[[ct]] <- r
}
loso_tab <- do.call(rbind, lapply(ctypes, function(ct) {
  r <- loso[[ct]]
  data.frame(celltype = ct, dropped_sample = rownames(r),
             dropped_group = ifelse(r[, "dropped_group"] == 1, "BP", "HC"),
             rho = r[, "rho"], retention = r[, "retention"])
}))
fwrite(loso_tab, file.path(tab, "TableS35_LOSO.csv"))
say("LOSO rho range ker=", paste(round(range(loso[["Keratinocyte"]][, "rho"], na.rm = TRUE), 3), collapse = "-"),
    " fib=", paste(round(range(loso[["Fibroblast"]][, "rho"], na.rm = TRUE), 3), collapse = "-"), sep = "")
stopCluster(cl)
say("DONE")
