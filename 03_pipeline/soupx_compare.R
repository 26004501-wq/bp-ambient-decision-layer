# Second-corrector arm: SoupX in "reduced mode" (no raw/empty-droplet matrix
# available; the filtered matrix is supplied as both tod and toc, per the
# approach used for filtered-only data in the 2026 ambient-RNA benchmark).
# Identical protocol to the DecontX arm: discovery subset, same clustering
# labels, pseudobulk DE stability raw vs SoupX-corrected vs DecontX-corrected.
# Output: TableS54_second_corrector_comparison.csv
suppressPackageStartupMessages({
  library(Seurat); library(SoupX); library(DESeq2); library(data.table); library(Matrix)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab <- file.path(root, "05_report/tables")
say <- function(..., sep = " ") cat("[soupx]", format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = sep)
options(error = function() { traceback(3); quit(status = 1, save = "no") })

say("loading pilot object")
o <- readRDS(file.path(root, "04_results/public_pilot/results/seurat_final_qc2.rds"))
cnt <- Seurat::GetAssayData(o, "RNA", "counts")
ct <- as.character(o$celltype)
meta <- as.data.frame(o@meta.data)
meta$cell_id <- rownames(meta)
grp <- as.character(o$group); comp <- as.character(o$compartment); sid <- as.character(o$sample_id)
say("cells=", ncol(cnt), sep = "")

## ---- 1. SoupX reduced mode --------------------------------------------------
say("SoupChannel (tod = toc, reduced mode)")
# Filtered matrix supplied as both tables. calcSoupProfile=FALSE because the
# default profile computation yields NaN for all-zero genes when tod=toc;
# we construct the profile deterministically instead.
sc <- SoupChannel(tod = cnt, toc = cnt, calcSoupProfile = FALSE)
tot <- Matrix::rowSums(cnt)
prof <- tot / sum(tot)
prof[is.na(prof)] <- 0
sc$soupProfile <- data.frame(est = prof, counts = as.numeric(tot))
sc <- setClusters(sc, ct)
say("autoEstCont")
sc <- autoEstCont(sc, tfidfMin = 1, soupQuantile = 0.9, doPlot = FALSE, verbose = TRUE)
say("estimated contamination fraction (global rho): ", sc$rho, sep = "")
say("adjustCounts")
top_soup <- paste(head(sc$soupProfile$est[order(sc$soupProfile$est, decreasing = TRUE), drop = FALSE], 5), collapse = ", ")
sx <- adjustCounts(sc, method = "subtraction", roundToInt = TRUE, verbose = 1)
rm(sc); gc(FALSE)
if (is.null(colnames(sx))) colnames(sx) <- colnames(cnt)
say("soup profile top estimates: ", top_soup, sep = "")

## ---- 2. DecontX arm already exists: load corrected from pilot QC2 -----------
dx_counts <- NULL
# pilot QC2 object stores corrected counts as a second assay if present
assay_names <- names(o@assays)
if (any(assay_names == "decontXcounts")) {
  dx_counts <- Seurat::GetAssayData(o, "decontXcounts", "counts")
} else {
  say("pilot object lacks corrected assay; recomputing DecontX for the comparison")
  suppressPackageStartupMessages(library(decontX))
  dx <- decontX::decontX(x = cnt, z = ct, maxIter = 300, verbose = FALSE)
  dx_counts <- dx$decontXcounts
  dx_counts@x <- round(dx_counts@x)
  if (is.null(colnames(dx_counts))) colnames(dx_counts) <- colnames(cnt)
  rm(dx); gc(FALSE)
}

## ---- 3. pseudobulk DE: raw / DecontX / SoupX -------------------------------
pd_skin <- unique(meta[comp == "skin" & grp %in% c("BP", "HC"),
                       c("cell_id", "sample_id", "group")])
de_pseudobulk <- function(m, ct_name) {
  cells_idx <- which(comp == "skin" & ct == ct_name & grp %in% c("BP", "HC"))
  mm <- m[, cells_idx, drop = FALSE]   # subset FIRST: boolean indexing on the
  # full 36k-column matrix would recycle the 987-long mask and corrupt samples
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
  a_dx  <- de_pseudobulk(dx_counts, ct_name)
  a_sx  <- de_pseudobulk(sx, ct_name)
  # persist per-arm DE tables for the CCS (correctorCheck) stage
  fwrite(a_raw, file.path(tab, sprintf("ccs_input_%s_raw.csv", ct_name)))
  fwrite(a_dx,  file.path(tab, sprintf("ccs_input_%s_DecontX.csv", ct_name)))
  fwrite(a_sx,  file.path(tab, sprintf("ccs_input_%s_SoupX.csv", ct_name)))
  # unified denominator: raw-significant genes judged on the raw matrix only;
  # a raw-significant gene absent from a corrector's own >=10-filtered matrix
  # counts as NOT retained (conservative), so both correctors share one denominator
  sig_genes <- a_raw$gene[!is.na(a_raw$padj) & a_raw$padj < 0.05]
  for (pair in list(list("DecontX", a_dx), list("SoupX", a_sx))) {
    z <- merge(a_raw, pair[[2]], by = "gene", suffixes = c("_raw", "_cor"))
    rho <- cor(z$lfc_raw, z$lfc_cor, method = "spearman", use = "complete.obs")
    cor_padj <- pair[[2]]$padj[match(sig_genes, pair[[2]]$gene)]
    ret <- if (length(sig_genes)) mean(!is.na(cor_padj) & cor_padj < 0.05) else NA
    rows[[length(rows) + 1]] <- data.frame(
      corrector = pair[[1]], celltype = ct_name, spearman_rho = round(rho, 4),
      n_sig_raw = length(sig_genes), retention = round(ret, 4))
    say(ct_name, " vs ", pair[[1]], ": rho=", round(rho, 4), " retention=", round(ret, 4),
        " (n_sig_raw=", length(sig_genes), ")", sep = "")
  }
  # key genes under both correctors
  for (g in c("CCL26", "TNC", "CCL13", "IFI27", "S100A8", "S100A9")) {
    for (lab in c("raw", "DecontX", "SoupX")) {
      src <- switch(lab, raw = a_raw, DecontX = a_dx, SoupX = a_sx)
      r <- src[src$gene == g, ]
      if (nrow(r)) {
        rows[[length(rows) + 1]] <- data.frame(
          corrector = paste0(lab, "_", g), celltype = ct_name,
          spearman_rho = round(r$lfc, 4), n_sig_raw = NA_integer_,
          retention = if (is.na(r$padj)) NA else if (r$padj < 0.05) 1 else 0)
      }
    }
  }
}
out <- do.call(rbind, rows)
fwrite(out, file.path(tab, "TableS54_second_corrector_comparison.csv"))
say("DONE")
