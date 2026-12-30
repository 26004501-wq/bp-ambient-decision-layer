# Third-corrector arm: scCDC (Genome Biology 2024; gene-specific correction),
# applied sample-by-sample as the method requires.  The installed scCDC v1.4
# is a local pure-R adaptation: its two Rcpp entropy helpers were replaced by
# algebraically identical tabulate-based R functions because this machine has
# no C++ toolchain (documented in the manuscript).
#
# Output: TableS72_scCDC_arm.csv (cohort DE stability + key genes),
#         TableS73_scCDC_gcgs.csv (per-sample GCG counts and top genes).

suppressPackageStartupMessages({
  library(Seurat); library(scCDC); library(Matrix); library(DESeq2); library(data.table)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab <- file.path(root, "05_report/tables")
say <- function(...) cat("[scCDC]", format(Sys.time(), "%H:%M:%S"), ..., "\n")
options(error = function() { traceback(3); quit(status = 1, save = "no") })

say("loading pilot object")
o <- readRDS(file.path(root, "04_results/public_pilot/results/seurat_final_qc2.rds"))
sel <- as.character(o$compartment) == "skin" & as.character(o$group) %in% c("BP", "HC")
cnt <- Seurat::GetAssayData(o, "RNA", "counts")[, sel, drop = FALSE]
meta <- as.data.frame(o@meta.data)[sel, , drop = FALSE]
ct <- as.character(o$celltype)[sel]
sid <- as.character(meta$sample_id)
grp <- as.character(meta$group)
say("cells=", ncol(cnt), " samples=", length(unique(sid)))

corr_list <- vector("list", length(unique(sid)))
gcg_rows <- list()
for (si in seq_along(unique(sid))) {
  s <- unique(sid)[si]
  idx <- which(sid == s)
  say("sample ", s, " (", length(idx), " cells)")
  t0 <- Sys.time()
  sub <- CreateSeuratObject(counts = cnt[, idx, drop = FALSE], meta.data = meta[idx, , drop = FALSE])
  # Seurat 5's AverageExpression() converts underscores in identity labels to
  # hyphens, while WhichCells() expects the original labels. scCDC's Cal_AUCs
  # therefore fails for labels such as "Plasma_cell1".  Use hyphenated labels
  # consistently so both functions resolve the same identities.
  Idents(sub) <- factor(gsub("_", "-", ct[idx]))
  gcg <- tryCatch(ContaminationDetection(sub, sample_name = s), error = function(e) {
    say("  detection failed: ", conditionMessage(e)); NULL
  })
  genes <- if (is.null(gcg)) character() else rownames(gcg)
  if (length(genes)) {
    cor <- tryCatch(ContaminationCorrection(sub, genes), error = function(e) {
      say("  correction failed: ", conditionMessage(e)); NULL
    })
  } else cor <- NULL
  if (!is.null(cor)) {
    m <- Seurat::GetAssayData(cor, assay = "Corrected", layer = "counts")
    m <- m[rownames(cnt), colnames(cnt)[idx], drop = FALSE]
    corr_list[[si]] <- m
  } else {
    corr_list[[si]] <- cnt[, idx, drop = FALSE]
  }
  gcg_rows[[si]] <- data.frame(sample_id = s, n_cells = length(idx),
                               n_GCG = length(genes),
                               top_GCG = paste(head(genes, 10), collapse = ";"),
                               elapsed_min = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2))
  say("  GCGs=", length(genes), " elapsed=", gcg_rows[[si]]$elapsed_min, " min")
  rm(sub, cor, gcg); gc(FALSE)
}
fwrite(do.call(rbind, gcg_rows), file.path(tab, "TableS73_scCDC_gcgs.csv"))
sc <- Reduce(Matrix::cbind2, corr_list)
stopifnot(identical(dim(cnt), dim(sc)))
say("combined corrected matrix assembled; added counts=",
    sum((sc - cnt)@x[(sc - cnt)@x > 0]))

de_pseudobulk <- function(m, ct_name) {
  cells_idx <- which(as.character(o$compartment)[sel] == "skin" &
                       ct == ct_name & grp %in% c("BP", "HC"))
  mm <- m[, cells_idx, drop = FALSE]
  key_all <- paste(sid[cells_idx], ct_name, sep = "|")
  key <- unique(key_all)
  pdg <- grp[cells_idx]
  pd <- data.frame(group = sapply(key, function(k) pdg[match(k, key_all)][1]),
                   row.names = key, stringsAsFactors = FALSE)
  pp <- Matrix::Matrix(0, nrow(mm), length(key), sparse = TRUE,
                       dimnames = list(rownames(mm), key))
  for (i in seq_along(key)) pp[, i] <- Matrix::rowSums(mm[, key_all == key[i], drop = FALSE])
  keep <- Matrix::rowSums(pp) >= 10
  pp <- pp[keep, , drop = FALSE]
  dd <- data.frame(group = factor(pd$group, levels = c("HC", "BP")))
  dds <- DESeqDataSetFromMatrix(as.matrix(round(pp)), dd, design = ~ group)
  dds <- suppressWarnings(suppressMessages(DESeq(dds, quiet = TRUE)))
  rr <- suppressMessages(results(dds, contrast = c("group", "BP", "HC")))
  data.frame(gene = rownames(rr), lfc = as.numeric(rr$log2FoldChange),
             padj = as.numeric(rr$padj))
}

rows <- list()
for (ct_name in c("Fibroblast1", "Keratinocyte1")) {
  a_raw <- de_pseudobulk(cnt, ct_name)
  a_cor <- de_pseudobulk(sc, ct_name)
  fwrite(a_raw, file.path(tab, sprintf("ccs_input_%s_raw_scCDCcheck.csv", ct_name)))
  fwrite(a_cor, file.path(tab, sprintf("ccs_input_%s_scCDC.csv", ct_name)))
  sig <- a_raw$gene[!is.na(a_raw$padj) & a_raw$padj < 0.05]
  cp <- a_cor$padj[match(sig, a_cor$gene)]
  ret <- if (length(sig)) mean(!is.na(cp) & cp < 0.05) else NA
  z <- merge(a_raw, a_cor, by = "gene", suffixes = c("_raw", "_cor"))
  sp <- cor(z$lfc_raw, z$lfc_cor, method = "spearman", use = "complete.obs")
  rows[[length(rows)+1]] <- data.frame(metric = "cohort", celltype = ct_name,
    n_sig_raw = length(sig), spearman_rho = round(sp, 4), retention = round(ret, 4),
    gene = NA_character_, lfc_raw = NA_real_, lfc_cor = NA_real_,
    padj_raw = NA_real_, padj_cor = NA_real_)
  for (g in c("CCL26", "TNC", "CCL13", "IFI27", "S100A8", "S100A9")) {
    r <- a_raw[a_raw$gene == g, ]; c0 <- a_cor[a_cor$gene == g, ]
    if (nrow(r) && nrow(c0)) {
      rows[[length(rows)+1]] <- data.frame(metric = "gene", celltype = ct_name,
        n_sig_raw = NA_integer_, spearman_rho = NA_real_, retention = NA_real_,
        gene = g, lfc_raw = round(r$lfc, 4), lfc_cor = round(c0$lfc, 4),
        padj_raw = signif(r$padj, 4), padj_cor = signif(c0$padj, 4))
    }
  }
  say(ct_name, ": retention=", round(ret, 4), " rho=", round(sp, 4))
}
fwrite(do.call(rbind, rows), file.path(tab, "TableS72_scCDC_arm.csv"))
say("DONE")
