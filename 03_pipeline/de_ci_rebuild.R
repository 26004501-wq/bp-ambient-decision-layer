# Reviewer round: rebuild full-cohort DE with lfcSE -> 95% CIs, and rewrite
# TableS28/TableS29 in the richer format (gene, celltype, baseMean, l2fc,
# lfcSE, CI_low, CI_high, stat, pvalue, padj). Same settings as qc2_full_de.R:
# DESeq2 ~group BP vs HC on skin pseudobulk, min 4/group, >=10 counts, BH.
suppressPackageStartupMessages({library(DESeq2); library(data.table); library(Matrix)})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
qdir <- file.path(root, "04_results/full_cohort/qc2")
tab  <- file.path(root, "05_report/tables")
say <- function(..., sep = " ") cat("[de_ci]", format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = sep)

mats <- readRDS(file.path(qdir, "pseudobulk_matrices.rds"))
pb <- mats$pb; pb_dec <- mats$pb_dec; rm(mats); gc(FALSE)
qm <- fread(file.path(tab, "TableS27_cell_metadata_qc_full.csv"))

ctypes <- c("Keratinocyte", "Fibroblast")
pd_by_ct <- lapply(ctypes, function(ct) {
  d <- unique(qm[compartment == "skin" & celltype == ct, .(sample_id, group)])
  d <- d[group %in% c("BP", "HC")]
  d$key <- paste(d$sample_id, ct, sep = "|")
  d[order(d$group, d$sample_id)]
})
names(pd_by_ct) <- ctypes

run_de <- function(m, pd, ct, label) {
  key <- paste(pd$sample_id, ct, sep = "|")
  mm <- as.matrix(m[, key, drop = FALSE])
  mm <- mm[Matrix::rowSums(mm) >= 10, , drop = FALSE]
  dd <- data.frame(group = factor(pd$group, levels = c("HC", "BP")))
  dds <- DESeqDataSetFromMatrix(round(mm), dd, design = ~ group)
  dds <- suppressWarnings(suppressMessages(DESeq(dds, quiet = TRUE)))
  rr <- suppressMessages(results(dds, contrast = c("group", "BP", "HC")))
  out <- data.frame(
    gene = rownames(rr), celltype = ct,
    baseMean = as.numeric(rr$baseMean),
    log2FoldChange = as.numeric(rr$log2FoldChange),
    lfcSE = as.numeric(rr$lfcSE),
    stat = as.numeric(rr$stat),
    pvalue = as.numeric(rr$pvalue),
    padj = as.numeric(rr$padj))
  # shrink-free 95% CI on the (unshrunken) LFC
  out$ci_low  <- out$log2FoldChange - 1.96 * out$lfcSE
  out$ci_high <- out$log2FoldChange + 1.96 * out$lfcSE
  fwrite(out, file.path(tab, label))
  say(label, ": ", nrow(out), " genes; sig(BH<0.05)=", sum(!is.na(out$padj) & out$padj < 0.05), sep = "")
  out
}

all_raw <- NULL; all_dec <- NULL
for (ct in ctypes) {
  all_raw <- rbind(all_raw, run_de(pb,     pd_by_ct[[ct]], ct, "TableS28_DE_raw_full.csv"))
  all_dec <- rbind(all_dec, run_de(pb_dec, pd_by_ct[[ct]], ct, "TableS29_DE_decont_full.csv"))
}
fwrite(all_raw, file.path(tab, "TableS28_DE_raw_full.csv"))
fwrite(all_dec, file.path(tab, "TableS29_DE_decont_full.csv"))
say("final: S28 rows=", nrow(all_raw), " S29 rows=", nrow(all_dec), sep = "")
say("DONE")
