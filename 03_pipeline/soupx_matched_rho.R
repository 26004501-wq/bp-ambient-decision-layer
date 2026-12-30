# Matched-contamination sensitivity for the two-corrector comparison.
#
# rationale: in the published reduced-mode SoupX arm autoEstCont returned a
# global rho of 0.01, whereas DecontX estimated mean contamination 0.0704 on
# the same pilot cells. The raw-vs-corrected verdict split could therefore be
# driven by contamination-fraction calibration rather than by tool identity.
# This script re-runs SoupX adjustCounts at rho = 0.01 / 0.05 / 0.07 on the
# identical filtered matrix, clustering and pseudobulk DE protocol, so the
# two explanations can be separated.
#
# Output: 05_report/tables/TableS66_soupx_matched_rho.csv

suppressPackageStartupMessages({
  library(Seurat); library(SoupX); library(DESeq2); library(data.table); library(Matrix)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab <- file.path(root, "05_report/tables")
say <- function(...) cat("[matchrho]", format(Sys.time(), "%H:%M:%S"), ..., "\n")
options(error = function() { traceback(3); quit(status = 1, save = "no") })

say("loading pilot object")
o <- readRDS(file.path(root, "04_results/public_pilot/results/seurat_final_qc2.rds"))
cnt <- Seurat::GetAssayData(o, "RNA", "counts")
ct  <- as.character(o$celltype)
sid <- as.character(o$sample_id)
grp <- as.character(o$group)
comp <- as.character(o$compartment)
say("cells=", ncol(cnt), " genes=", nrow(cnt))

## SoupChannel built exactly as in soupx_compare.R (reduced mode)
say("building SoupChannel (tod = toc, deterministic soup profile)")
sc <- SoupChannel(tod = cnt, toc = cnt, calcSoupProfile = FALSE)
tot <- Matrix::rowSums(cnt)
prof <- tot / sum(tot)
prof[is.na(prof)] <- 0
sc$soupProfile <- data.frame(est = prof, counts = as.numeric(tot))
sc <- setClusters(sc, ct)

## identical pseudobulk DE function to soupx_compare.R / seed_sensitivity.R
de_pseudobulk <- function(m, ct_name) {
  cells_idx <- which(comp == "skin" & ct == ct_name & grp %in% c("BP", "HC"))
  mm <- m[, cells_idx, drop = FALSE]
  key_all <- paste(sid[cells_idx], ct_name, sep = "|")
  key <- unique(key_all)
  pdg <- grp[cells_idx]
  pd <- data.frame(group = sapply(key, function(k) pdg[match(k, key_all)][1]),
                   row.names = key, stringsAsFactors = FALSE)
  pp <- Matrix::Matrix(0, nrow(m), length(key), sparse = TRUE,
                       dimnames = list(rownames(m), key))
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

key_genes <- c("CCL26", "TNC", "CCL13", "IFI27", "S100A8", "S100A9")
rows <- list()
for (rho in c(0.01, 0.05, 0.07)) {
  say("adjustCounts at rho=", rho)
  # SoupX stores per-cell rho in metaData; autoEstCont normally populates it.
  sc$metaData$rho <- rep(rho, nrow(sc$metaData))
  sx <- adjustCounts(sc, method = "subtraction", roundToInt = TRUE, verbose = 0)
  if (is.null(colnames(sx))) colnames(sx) <- colnames(cnt)
  for (ct_name in c("Fibroblast1", "Keratinocyte1")) {
    a_raw <- de_pseudobulk(cnt, ct_name)
    a_cor <- de_pseudobulk(sx, ct_name)
    sig <- a_raw$gene[!is.na(a_raw$padj) & a_raw$padj < 0.05]   # unified raw-only denominator
    cp <- a_cor$padj[match(sig, a_cor$gene)]
    ret <- if (length(sig)) mean(!is.na(cp) & cp < 0.05) else NA
    z <- merge(a_raw, a_cor, by = "gene", suffixes = c("_raw", "_cor"))
    sp <- cor(z$lfc_raw, z$lfc_cor, method = "spearman", use = "complete.obs")
    rows[[length(rows)+1]] <- data.frame(
      metric = "cohort", rho = rho, celltype = ct_name,
      n_sig_raw = length(sig), spearman_rho = round(sp, 4), retention = round(ret, 4),
      gene = NA_character_, lfc_raw = NA_real_, lfc_cor = NA_real_,
      padj_raw = NA_real_, padj_cor = NA_real_)
    for (g in key_genes) {
      r <- a_raw[a_raw$gene == g, ]; c0 <- a_cor[a_cor$gene == g, ]
      if (nrow(r) && nrow(c0)) {
        rows[[length(rows)+1]] <- data.frame(
          metric = "gene", rho = rho, celltype = ct_name,
          n_sig_raw = NA_integer_, spearman_rho = NA_real_, retention = NA_real_,
          gene = g, lfc_raw = round(r$lfc, 4), lfc_cor = round(c0$lfc, 4),
          padj_raw = signif(r$padj, 4), padj_cor = signif(c0$padj, 4))
      }
    }
    say("  ", ct_name, ": n_sig_raw=", length(sig), " rho=", round(sp, 4),
        " retention=", round(ret, 4))
  }
  rm(sx); gc(FALSE)
}
out <- do.call(rbind, rows)
fwrite(out, file.path(tab, "TableS66_soupx_matched_rho.csv"))
say("DONE -> TableS66_soupx_matched_rho.csv")
