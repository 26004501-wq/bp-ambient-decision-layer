# P0-1: full-cohort (33 samples) doublet detection + ambient RNA correction
# and cell-type-stratified DE stability. Runs on the 95,463-cell Seurat object.
# Outputs use TableS25-S30 so the 13-sample pilot tables remain untouched.
suppressPackageStartupMessages({
  library(Seurat); library(SingleCellExperiment); library(scDblFinder)
  library(decontX); library(data.table); library(ggplot2); library(dplyr)
  library(DESeq2); library(Matrix)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
res_dir <- file.path(root, "04_results/full_cohort/results")
out_dir <- file.path(root, "04_results/full_cohort/qc2")
tab_dir <- file.path(root, "05_report/tables")
fig_dir <- file.path(root, "05_report/figures")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
set.seed(42)
say <- function(..., sep = " ") cat("[qc2_full]", format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = sep)
t0 <- Sys.time()

say("loading full-cohort object")
o <- readRDS(file.path(res_dir, "seurat_final.rds"))
cnt <- Seurat::GetAssayData(o, assay = "RNA", layer = "counts")
meta <- as.data.frame(o@meta.data)
meta$cell_id <- rownames(meta)
ct <- as.character(meta$celltype)
sid <- as.character(meta$sample_id)
rm(o); gc(FALSE)
say("cells=", ncol(cnt), " genes=", nrow(cnt), " nnz=", length(cnt@x), sep = "")

## ---- 1. scDblFinder (per sample) ------------------------------------------
say("scDblFinder start")
sce <- SingleCellExperiment(assays = list(counts = cnt),
                           colData = DataFrame(meta, row.names = meta$cell_id))
sce <- scDblFinder(sce, samples = sce$sample_id, dbr = NULL, verbose = FALSE)
is_doublet <- as.character(sce$scDblFinder.class) == "doublet"
dbl_score <- as.numeric(sce$scDblFinder.score)
names(is_doublet) <- names(dbl_score) <- colnames(cnt)
rm(sce); gc(FALSE)
say("doublets=", sum(is_doublet, na.rm = TRUE), " rate=",
    round(mean(is_doublet, na.rm = TRUE), 4), sep = "")

dbl_summary <- data.frame(
  sample_id = unique(sid), stringsAsFactors = FALSE)
dbl_summary$comp_group <- vapply(dbl_summary$sample_id, function(s) {
  z <- meta[sid == s, ]; paste0(z$group[1], "-", z$compartment[1])
}, character(1))
dbl_summary$n_cells <- vapply(dbl_summary$sample_id, function(s) sum(sid == s), integer(1))
dbl_summary$n_doublets <- vapply(dbl_summary$sample_id, function(s)
  sum(is_doublet[sid == s], na.rm = TRUE), integer(1))
dbl_summary$doublet_rate <- dbl_summary$n_doublets / dbl_summary$n_cells
dbl_summary$median_dbl_score <- vapply(dbl_summary$sample_id, function(s)
  median(dbl_score[sid == s], na.rm = TRUE), numeric(1))
fwrite(dbl_summary, file.path(tab_dir, "TableS25_doublet_full.csv"))

## ---- 2. DecontX ------------------------------------------------------------
say("decontX start")
dx <- decontX::decontX(x = cnt, z = ct, maxIter = 300, verbose = FALSE)
cont <- as.numeric(dx$contamination)
names(cont) <- colnames(cnt)
decon_counts <- dx$decontXcounts
decon_counts@x <- round(decon_counts@x)   # in-place: avoids dense coercion
if (is.null(colnames(decon_counts))) colnames(decon_counts) <- colnames(cnt)
if (is.null(rownames(decon_counts))) rownames(decon_counts) <- rownames(cnt)
rm(dx); gc(FALSE)
say("mean contamination=", round(mean(cont), 4), sep = "")

qm <- data.frame(sample_id = sid, patient_id = meta$patient_id, group = meta$group,
                 compartment = meta$compartment, celltype = ct,
                 contamination = cont, is_doublet = is_doublet,
                 dbl_score = dbl_score, stringsAsFactors = FALSE)
qm$comp_group <- paste0(qm$group, "-", qm$compartment)
fwrite(qm, file.path(tab_dir, "TableS27_cell_metadata_qc_full.csv"))

decon_summary <- qm %>% group_by(celltype, comp_group) %>%
  summarise(n_cells = n(), mean_contamination = mean(contamination),
            median_contamination = median(contamination),
            q75_contamination = quantile(contamination, 0.75), .groups = "drop")
fwrite(as.data.frame(decon_summary), file.path(tab_dir, "TableS26_decontx_full_by_celltype.csv"))

## ---- 3. pseudobulk DE: BP vs HC skin, keratinocytes / fibroblasts ----------
say("pseudobulk aggregation")
grp_key <- paste(sid, ct, sep = "|")
ug <- unique(grp_key)
pb <- Matrix::Matrix(0, nrow(cnt), length(ug), sparse = TRUE,
                     dimnames = list(rownames(cnt), ug))
for (i in seq_along(ug)) pb[, i] <- Matrix::rowSums(cnt[, grp_key == ug[i], drop = FALSE])
pb_dec <- Matrix::Matrix(0, nrow(cnt), length(ug), sparse = TRUE,
                         dimnames = list(rownames(cnt), ug))
for (i in seq_along(ug)) pb_dec[, i] <- Matrix::rowSums(decon_counts[, grp_key == ug[i], drop = FALSE])
# Keep sample-level pseudobulk matrices for sample-level bootstrap / permutation (P0-2).
saveRDS(list(pb = pb, pb_dec = pb_dec), file.path(out_dir, "pseudobulk_matrices.rds"))
rm(cnt, decon_counts); gc(FALSE)

pd <- data.frame(key = ug, sample_id = sub("\\|.*$", "", ug),
                 celltype = sub("^.*\\|", "", ug), stringsAsFactors = FALSE)
pd$patient_id <- meta$patient_id[match(pd$sample_id, meta$sample_id)]
pd$group <- meta$group[match(pd$sample_id, meta$sample_id)]
pd$compartment <- meta$compartment[match(pd$sample_id, meta$sample_id)]

run_de <- function(m, label) {
  res <- list()
  for (ctype in c("Keratinocyte1", "Fibroblast1")) {
    d <- pd[pd$compartment == "skin" & pd$celltype == ctype & pd$group %in% c("BP", "HC"), ]
    if (nrow(d) < 4) next
    mm <- as.matrix(m[, d$key])
    mm <- mm[Matrix::rowSums(mm) > 0, , drop = FALSE]
    d$group <- factor(d$group, levels = c("HC", "BP"))
    dds <- DESeqDataSetFromMatrix(round(mm), d, design = ~ group)
    dds <- DESeq(dds, quiet = TRUE)
    rr <- as.data.frame(results(dds, contrast = c("group", "BP", "HC")))
    rr$gene <- rownames(rr); rr$celltype <- ctype; rr$method <- label
    res[[ctype]] <- rr
  }
  do.call(rbind, res)
}
say("DESeq2 raw")
d_raw <- run_de(pb, "raw")
say("DESeq2 corrected")
d_dec <- run_de(pb_dec, "decontaminated")
fwrite(as.data.frame(d_raw), file.path(tab_dir, "TableS28_DE_raw_full.csv"))
fwrite(as.data.frame(d_dec), file.path(tab_dir, "TableS29_DE_decont_full.csv"))

cmp <- merge(d_raw[, c("gene", "celltype", "log2FoldChange")],
             d_dec[, c("gene", "celltype", "log2FoldChange")],
             by = c("gene", "celltype"), suffixes = c("_raw", "_dec"))
st <- lapply(split(cmp, cmp$celltype), function(d) data.frame(
  celltype = d$celltype[1], n_genes = nrow(d),
  spearman_rho = cor(d$log2FoldChange_raw, d$log2FoldChange_dec,
                     method = "spearman", use = "complete.obs")))
rho <- do.call(rbind, st)
sg <- merge(d_raw[, c("gene", "celltype", "padj")],
            d_dec[, c("gene", "celltype", "padj")],
            by = c("gene", "celltype"), suffixes = c("_raw", "_dec"))
sg <- sg[!is.na(sg$padj_raw) & sg$padj_raw < 0.05, ]
sg$still <- !is.na(sg$padj_dec) & sg$padj_dec < 0.05
ret <- sg %>% group_by(celltype) %>% summarise(
  n_sig_raw = n(), n_still_sig = sum(still), frac_still_sig = mean(still),
  .groups = "drop")
full_stab <- merge(rho, as.data.frame(ret), by = "celltype")
fwrite(full_stab, file.path(tab_dir, "TableS30_DE_stability_full.csv"))
say("stability:\n", paste(capture.output(print(full_stab)), collapse = "\n"), sep = "")

## ---- 4. QC figure ----------------------------------------------------------
say("figures")
p1 <- ggplot(dbl_summary, aes(x = reorder(sample_id, doublet_rate), y = doublet_rate,
                              fill = comp_group)) +
  geom_col() + coord_flip() + theme_bw() +
  labs(x = "", y = "Doublet rate", title = "scDblFinder doublet rate (33 samples)")
p2 <- ggplot(as.data.frame(decon_summary),
             aes(x = reorder(celltype, mean_contamination), y = mean_contamination)) +
  geom_col(fill = "#8DA0CB") + coord_flip() + theme_bw() +
  labs(x = "", y = "Mean DecontX contamination", title = "Contamination by cell type (33 samples)")
p3 <- ggplot(qm, aes(x = contamination, colour = is_doublet)) +
  geom_density(linewidth = 0.4) + theme_bw() +
  labs(x = "DecontX contamination", title = "Contamination vs doublet status")
ggsave(file.path(fig_dir, "FigQC_full33.png"), p1 / p2 / p3,
       width = 11, height = 13, dpi = 200)

saveRDS(list(meta = qm, doublet = is_doublet, contamination = cont,
             stability = full_stab, de_raw = d_raw, de_dec = d_dec),
        file.path(out_dir, "qc2_full_summary.rds"))
say("elapsed=", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min", sep = "")
say("DONE")
