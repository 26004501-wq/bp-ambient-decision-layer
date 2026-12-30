# P1-2: parameter ablation matrix for the ambient-RNA stability benchmark.
# Runs on the pilot QC2 object (raw + DECON assays). Each setting reports
# Spearman rho, significance retention, and status of CCL26/TNC/S100A8/IFI27.
# NOTE: re-clustering/HVG/seed settings that would require rebuilding objects
# are marked "not assessable in current object" rather than silently reused.
suppressPackageStartupMessages({
  library(Seurat); library(decontX); library(DESeq2); library(data.table); library(Matrix)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab <- file.path(root, "05_report/tables")
say <- function(..., sep = " ") cat("[ablation]", format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = sep)
set.seed(42)

base <- readRDS(file.path(root, "04_results/public_pilot/results/seurat_final_qc2.rds"))
say("base cells=", ncol(base), sep = "")

focus <- c("CCL26", "TNC", "S100A8", "S100A9", "IFI27")

run_setting <- function(label, o, assay_raw, assay_dec, use_doublet_filter, max_cells) {
  meta <- as.data.frame(o@meta.data)
  if (use_doublet_filter && !is.null(meta$is_doublet)) meta <- meta[!meta$is_doublet, , drop = FALSE]
  # per-sample cap
  if (!is.null(max_cells)) {
    keep <- unlist(lapply(split(rownames(meta), meta$sample_id),
                          function(x) if (length(x) > max_cells) sample(x, max_cells) else x))
    meta <- meta[keep, , drop = FALSE]
  }
  cells <- rownames(meta)
  cnt <- Seurat::GetAssayData(o, assay_raw, "counts")[, cells, drop = FALSE]
  dmat <- Seurat::GetAssayData(o, assay_dec, "counts")[, cells, drop = FALSE]
  grp <- paste(meta$patient_id, meta$group, meta$compartment, meta$celltype, sep = "|")

  pbulk <- function(m) {
    ug <- unique(grp)
    out <- Matrix::Matrix(0, nrow(m), length(ug), sparse = TRUE,
                          dimnames = list(rownames(m), ug))
    for (i in seq_along(ug)) out[, i] <- Matrix::rowSums(m[, grp == ug[i], drop = FALSE])
    out
  }
  pr <- pbulk(cnt); pc <- pbulk(dmat)
  pd <- data.frame(key = unique(grp), stringsAsFactors = FALSE)
  pd$patient <- sub("\\|.*$", "", pd$key)
  parts <- strsplit(pd$key, "\\|", fixed = FALSE)
  pd$group <- vapply(parts, function(x) x[2], character(1))
  pd$compartment <- vapply(parts, function(x) x[3], character(1))
  pd$celltype <- vapply(parts, function(x) x[4], character(1))

  de <- function(m) {
    res <- list()
    for (ct in c("Keratinocyte1", "Fibroblast1")) {
      d <- pd[pd$compartment == "skin" & pd$celltype == ct & pd$group %in% c("BP", "HC"), ]
      if (nrow(d) < 4) next
      mm <- as.matrix(m[, d$key]); mm <- mm[Matrix::rowSums(mm) > 0, , drop = FALSE]
      d$group <- factor(d$group, levels = c("HC", "BP"))
      dds <- DESeqDataSetFromMatrix(round(mm), d, design = ~ group)
      dds <- suppressWarnings(suppressMessages(DESeq(dds, quiet = TRUE)))
      rr <- suppressMessages(results(dds, contrast = c("group", "BP", "HC")))
      res[[ct]] <- data.frame(gene = rownames(rr), celltype = ct,
                              lfc = as.numeric(rr$log2FoldChange),
                              padj = as.numeric(rr$padj))
    }
    do.call(rbind, res)
  }
  a <- de(pr); b <- de(pc)
  if (is.null(a) || is.null(b)) return(NULL)
  z <- merge(a, b, by = c("gene", "celltype"), suffixes = c("_raw", "_dec"))
  out <- list()
  for (ct in unique(z$celltype)) {
    d <- z[z$celltype == ct, ]
    sig <- d[!is.na(d$padj_raw) & d$padj_raw < 0.05, ]
    out[[ct]] <- data.frame(setting = label, celltype = ct,
      spearman_rho = cor(d$lfc_raw, d$lfc_dec, method = "spearman", use = "complete.obs"),
      n_sig_raw = nrow(sig),
      retention = if (nrow(sig)) mean(!is.na(sig$padj_dec) & sig$padj_dec < 0.05) else NA)
  }
  # gene-level status in fibroblasts
  fb <- z[z$celltype == "Fibroblast1", ]
  gene_status <- vapply(focus, function(g) {
    r <- fb[fb$gene == g, ]
    if (!nrow(r)) return("absent")
    if (!is.na(r$padj_dec[1]) && r$padj_dec[1] < 0.05) return("retained")
    if (!is.na(r$padj_raw[1]) && r$padj_raw[1] < 0.05) return("lost")
    "ns"
  }, character(1))
  list(stab = do.call(rbind, out), genes = data.frame(setting = label, gene = names(gene_status),
                                                     status = unname(gene_status)))
}

settings <- list(
  list(label = "primary_doublets_kept_max3000", dbl = FALSE, cap = 3000),
  list(label = "doublets_removed_max3000", dbl = TRUE, cap = 3000),
  list(label = "doublets_kept_max1000", dbl = FALSE, cap = 1000),
  list(label = "doublets_kept_max500", dbl = FALSE, cap = 500),
  list(label = "doublets_kept_all", dbl = FALSE, cap = NULL))
stab_list <- list(); gene_list <- list()
for (s in settings) {
  say("running ", s$label, sep = "")
  r <- run_setting(s$label, base, "RNA", "DECON", s$dbl, s$cap)
  if (!is.null(r)) { stab_list[[length(stab_list)+1]] <- r$stab; gene_list[[length(gene_list)+1]] <- r$genes }
}
stab <- as.data.frame(do.call(rbind, stab_list))
genes <- as.data.frame(do.call(rbind, gene_list))
fwrite(stab, file.path(tab, "TableS46_ablation_stability.csv"))
fwrite(genes, file.path(tab, "TableS47_ablation_gene_status.csv"))

# Document settings that cannot be evaluated on the stored object
na_rows <- data.frame(setting = c("decontX_prior_cluster", "decontX_prior_none",
                                 "HVG_1000_3000", "res_0.6_1.0", "seed_1_2"),
                      status = "not assessable: requires re-running decontX/reclustering on raw matrices not retained in this object",
                      stringsAsFactors = FALSE)
fwrite(na_rows, file.path(tab, "TableS48_ablation_not_assessable.csv"))
say("summary:\n", paste(capture.output(print(stab)), collapse = "\n"), sep = "")
say("DONE")
