# Reviewer round: random-seed sensitivity of the QC2 pipeline on the
# discovery subset (scDblFinder + DecontX rerun under seeds 42/123/777).
# Reports doublet rate, mean contamination, and the DE-stability metrics
# per seed, to show conclusions do not hinge on one random draw.
# Output: TableS52_seed_sensitivity.csv
suppressPackageStartupMessages({
  library(Seurat); library(scDblFinder); library(decontX)
  library(DESeq2); library(data.table); library(Matrix)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab <- file.path(root, "05_report/tables")
say <- function(..., sep = " ") cat("[seed]", format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = sep)

say("loading pilot object")
o <- readRDS(file.path(root, "04_results/public_pilot/results/seurat_final_qc2.rds"))
cnt <- Seurat::GetAssayData(o, "RNA", "counts")
ct <- as.character(o$celltype)
sid <- as.character(o$sample_id)
grp <- as.character(o$group)
comp <- as.character(o$compartment)
meta <- data.frame(cell_id = colnames(cnt), sample_id = sid, group = grp,
                   compartment = comp, celltype = ct)
sel <- comp == "skin" & grp %in% c("BP", "HC")
say("cells=", ncol(cnt), sep = "")

de_stab <- function(m, cells_idx, ct_name) {
  mm <- m[, cells_idx, drop = FALSE]
  pd_full <- meta[cells_idx, c("sample_id", "group"), drop = FALSE]
  key_all <- paste(pd_full$sample_id, ct_name, sep = "|")
  key <- unique(key_all)
  pd <- pd_full[match(key, key_all), , drop = FALSE]
  pp <- Matrix::Matrix(0, nrow(m), length(key), sparse = TRUE,
                       dimnames = list(rownames(m), key))
  for (i in seq_along(key)) pp[, i] <- Matrix::rowSums(mm[, key_all == key[i], drop = FALSE])
  dd <- data.frame(group = factor(pd$group, levels = c("HC", "BP")))
  keep <- Matrix::rowSums(pp) >= 10
  pp <- pp[keep, , drop = FALSE]
  dds <- DESeqDataSetFromMatrix(as.matrix(round(pp)), dd, design = ~ group)
  dds <- suppressWarnings(suppressMessages(DESeq(dds, quiet = TRUE)))
  rr <- suppressMessages(results(dds, contrast = c("group", "BP", "HC")))
  data.frame(gene = rownames(rr), lfc = as.numeric(rr$log2FoldChange),
             padj = as.numeric(rr$padj))
}

rows <- list()
for (sd in c(42L, 123L, 777L)) {
  say("seed ", sd, ": scDblFinder", sep = "")
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = cnt))
  sce <- scDblFinder(sce, samples = sid, dbr = NULL, verbose = FALSE,
                     BPPARAM = BiocParallel::SerialParam())
  dbl_rate <- mean(SummarizedExperiment::colData(sce)$scDblFinder.class == "doublet")

  say("seed ", sd, ": DecontX", sep = "")
  set.seed(sd)
  dx <- decontX::decontX(x = cnt, z = ct, maxIter = 300, verbose = FALSE)
  cont <- mean(as.numeric(dx$contamination))
  dec <- dx$decontXcounts
  dec@x <- round(dec@x)
  if (is.null(colnames(dec))) colnames(dec) <- colnames(cnt)
  rm(dx); gc(FALSE)

  say("seed ", sd, ": DE stability", sep = "")
  fib_idx <- which(comp == "skin" & ct == "Fibroblast1" & grp %in% c("BP", "HC"))
  ker_idx <- which(comp == "skin" & ct == "Keratinocyte1" & grp %in% c("BP", "HC"))
  for (pair in list(list("Fibroblast1", fib_idx), list("Keratinocyte1", ker_idx))) {
    ct_name <- pair[[1]]; idx <- pair[[2]]
    a <- de_stab(cnt, idx, ct_name)
    b <- de_stab(dec, idx, ct_name)
    z <- merge(a, b, by = "gene", suffixes = c("_raw", "_dec"))
    rho <- cor(z$lfc_raw, z$lfc_dec, method = "spearman", use = "complete.obs")
    sig <- z[!is.na(z$padj_raw) & z$padj_raw < 0.05, ]
    ret <- if (nrow(sig)) mean(!is.na(sig$padj_dec) & sig$padj_dec < 0.05) else NA
    rows[[length(rows) + 1]] <- data.frame(
      seed = sd, metric_set = "discovery_subset_QC2", celltype = ct_name,
      doublet_rate = if (ct_name == "Fibroblast1") round(dbl_rate, 4) else NA,
      mean_contamination = if (ct_name == "Fibroblast1") round(cont, 4) else NA,
      spearman_rho = round(rho, 4), n_sig_raw = nrow(sig),
      retention = round(ret, 4))
  }
  rm(sce, dec); gc(FALSE)
}
out <- do.call(rbind, rows)
fwrite(out, file.path(tab, "TableS52_seed_sensitivity.csv"))
say("results:\n", paste(capture.output(print(out)), collapse = "\n"), sep = "")
say("DONE")
