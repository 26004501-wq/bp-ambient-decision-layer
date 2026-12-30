# Doublet detection (scDblFinder) + ambient RNA correction (DecontX via celda)
# Applied to the public BP scRNA cohort (13 samples, 36,191 cells)
suppressPackageStartupMessages({
  library(Seurat); library(SingleCellExperiment); library(scDblFinder)
  library(decontX); library(data.table); library(ggplot2); library(patchwork)
  library(dplyr); library(tidyr)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
res_dir <- file.path(root, "04_results/public_pilot/results")
tab_dir <- file.path(root, "05_report/tables")
fig_dir <- file.path(root, "05_report/figures")
set.seed(42)
say <- function(...) cat("[qc2]", ..., "\n", sep = "")

o <- readRDS(file.path(res_dir, "seurat_final.rds"))
o$comp_group <- factor(paste0(o$group, "-", o$compartment),
                       levels = c("HC-skin", "BP-skin", "BP-blister", "HC-pbmc"))

## ---- 1. scDblFinder --------------------------------------------------------
say("scDblFinder...")
sce <- as.SingleCellExperiment(o, assay = "RNA")
sce <- scDblFinder(sce, samples = sce$sample_id, dbr = NULL, verbose = FALSE)
say("scDblFinder colnames:", paste(grep("scDbl|doublet", names(colData(sce)), value = TRUE), collapse = ", "))
cls <- as.character(sce$scDblFinder.class)
scr <- as.numeric(sce$scDblFinder.score)
if (is.null(cls) || all(is.na(cls))) stop("scDblFinder produced no class column")
o$is_doublet <- cls == "doublet"
o$dbl_score <- scr
o$dbl_class <- cls
say("doublets called:", sum(o$is_doublet, na.rm = TRUE), " / ", ncol(o),
    " rate=", round(mean(o$is_doublet, na.rm = TRUE), 4))

dbl_summary <- as.data.frame(o@meta.data) %>%
  group_by(sample_id, comp_group) %>%
  summarise(n_cells = n(), n_doublets = sum(is_doublet, na.rm = TRUE),
            doublet_rate = mean(is_doublet, na.rm = TRUE),
            median_dbl_score = median(dbl_score, na.rm = TRUE), .groups = "drop")
fwrite(dbl_summary, file.path(tab_dir, "TableS15_doublet_per_sample.csv"))

## ---- 2. DecontX (celda) ----------------------------------------------------
say("DecontX...")
cnt <- Seurat::GetAssayData(o, assay = "RNA", layer = "counts")
clusters <- o$celltype
set.seed(42)
dx <- decontX::decontX(x = cnt, z = clusters, maxIter = 300, verbose = FALSE)
cont <- dx$contamination
o$decontx_contamination <- as.numeric(cont)
say("mean contamination:", round(mean(o$decontx_contamination), 4))

decon_summary <- as.data.frame(o@meta.data) %>%
  group_by(celltype, comp_group) %>%
  summarise(n_cells = n(),
            mean_contamination = mean(decontx_contamination),
            median_contamination = median(decontx_contamination),
            q75_contamination = quantile(decontx_contamination, 0.75), .groups = "drop")
fwrite(decon_summary, file.path(tab_dir, "TableS16_decontx_by_celltype.csv"))

## corrected counts (decontaminated) for downstream stability check
decon_counts <- dx$decontXcounts
decon_counts@x <- round(decon_counts@x)          # in-place rounding, avoids dense coercion
if (is.null(colnames(decon_counts))) colnames(decon_counts) <- colnames(o)
if (is.null(rownames(decon_counts)) && nrow(decon_counts) == nrow(o)) rownames(decon_counts) <- rownames(o)
o[["DECON"]] <- CreateAssayObject(counts = decon_counts)
say("DECON assay added")

## ---- 3. QC figure ----------------------------------------------------------
p1 <- ggplot(dbl_summary, aes(x = reorder(sample_id, doublet_rate), y = doublet_rate, fill = comp_group)) +
  geom_col() + coord_flip() + theme_bw() +
  scale_fill_manual(values = c("HC-skin" = "#8DA0CB", "BP-skin" = "#E78AC3",
                               "BP-blister" = "#FC8D62", "HC-pbmc" = "#A6D854")) +
  labs(x = "", y = "Doublet rate", title = "scDblFinder doublet rate per sample")
p2 <- ggplot(as.data.frame(o@meta.data),
             aes(x = reorder(celltype, decontx_contamination, FUN = median),
                 y = decontx_contamination, fill = comp_group)) +
  geom_boxplot(outlier.size = 0.3) + coord_flip() + theme_bw() +
  scale_fill_manual(values = c("HC-skin" = "#8DA0CB", "BP-skin" = "#E78AC3",
                               "BP-blister" = "#FC8D62", "HC-pbmc" = "#A6D854")) +
  labs(x = "", y = "DecontX contamination", title = "Ambient contamination by cell type")
p3 <- ggplot(as.data.frame(o@meta.data),
             aes(x = decontx_contamination, color = is_doublet)) +
  geom_density(linewidth = 0.5) + theme_bw() +
  labs(x = "DecontX contamination", title = "Contamination vs doublet status")
fig_qc <- p1 / p2 / p3 + plot_layout(heights = c(1, 1.3, 0.8))
ggsave(file.path(fig_dir, "Fig1C_qc_new.png"), fig_qc, width = 12, height = 12, dpi = 300)
ggsave(file.path(fig_dir, "Fig1C_qc_new.pdf"), fig_qc, width = 12, height = 12)

## ---- 4. DE stability: BP vs HC skin, keratinocytes & fibroblasts -----------
say("DE stability check...")
suppressPackageStartupMessages({library(DESeq2); library(edgeR)})
meta <- as.data.frame(o@meta.data)
meta$cell_id <- rownames(meta)
meta <- meta[, c("cell_id", "sample_id", "patient_id", "group", "compartment",
                 "celltype", "is_doublet", "decontx_contamination")]
write.csv(meta, file.path(tab_dir, "TableS17_cell_metadata_qc.csv"), row.names = FALSE)

run_pbulk <- function(assay_use, label) {
  o2 <- o
  DefaultAssay(o2) <- assay_use
  o2$group_key <- paste(o2$patient_id, o2$group, o2$compartment, o2$celltype, sep = "|")
  pb <- AggregateExpression(o2, group.by = "group_key", assays = assay_use,
                           return.seurat = FALSE)[[assay_use]]
  ids <- colnames(pb)
  parts <- t(sapply(ids, function(k) strsplit(k, "|", fixed = TRUE)[[1]]))
  pd <- data.frame(group_key = ids, patient = parts[, 1], group = parts[, 2],
                   compartment = parts[, 3], celltype = parts[, 4], stringsAsFactors = FALSE)
  out_all <- list()
  for (cty in c("Keratinocyte1", "Fibroblast1")) {
    d <- pd[pd$compartment == "skin" & pd$celltype == cty & pd$group %in% c("BP", "HC"), ]
    if (nrow(d) < 4) next
    m <- pb[, d$group_key]
    m <- m[Matrix::rowSums(m) > 0, ]
    if (nrow(m) < 100) next
    dds <- DESeqDataSetFromMatrix(round(as.matrix(m)), d, design = ~ group)
    dds <- DESeq(dds, quiet = TRUE)
    rr <- results(dds, contrast = c("group", "BP", "HC"))
    out <- as.data.frame(rr)
    out$gene <- rownames(out); out$celltype <- cty; out$method <- label
    out_all[[cty]] <- out
  }
  do.call(rbind, out_all)
}
d_raw <- run_pbulk("RNA", "raw")
d_dec <- run_pbulk("DECON", "decontaminated")
fwrite(as.data.frame(d_raw), file.path(tab_dir, "TableS18_DE_raw_ker_fib.csv"))
fwrite(as.data.frame(d_dec), file.path(tab_dir, "TableS19_DE_decont_ker_fib.csv"))

cmp <- merge(as.data.frame(d_raw[, c("gene", "celltype", "log2FoldChange")]),
             as.data.frame(d_dec[, c("gene", "celltype", "log2FoldChange")]),
             by = c("gene", "celltype"), suffixes = c("_raw", "_dec"))
rho_rows <- lapply(split(cmp, cmp$celltype), function(d) {
  rho <- tryCatch(cor(d$log2FoldChange_raw, d$log2FoldChange_dec,
                      method = "spearman", use = "complete.obs"), error = function(e) NA)
  data.frame(celltype = d$celltype[1], n = nrow(d), spearman_rho = rho)
})
rho_by <- do.call(rbind, rho_rows)
write.csv(rho_by, file.path(tab_dir, "TableS20_DE_stability_rho.csv"), row.names = FALSE)
say("DE stability rho:", paste0(rho_by$celltype, "=", round(rho_by$spearman_rho, 3), collapse = "; "))

# top-gene agreement (padj<0.05 in raw)
sig <- merge(as.data.frame(d_raw[, c("gene", "celltype", "padj", "log2FoldChange")]),
             as.data.frame(d_dec[, c("gene", "celltype", "padj")]),
             by = c("gene", "celltype"), suffixes = c("_raw", "_dec"))
agree <- sig[sig$padj_raw < 0.05, ]
agree$still_sig <- agree$padj_dec < 0.05
stability <- agree %>% group_by(celltype) %>%
  summarise(n_sig_raw = n(), n_still_sig = sum(still_sig),
            frac_still_sig = mean(still_sig), .groups = "drop")
fwrite(as.data.frame(stability), file.path(tab_dir, "TableS21_DE_significance_stability.csv"))
say("significance stability:", paste0(stability$celltype, "=", round(stability$frac_still_sig, 2), collapse = "; "))

saveRDS(o, file.path(res_dir, "seurat_final_qc2.rds"))
say("saved seurat_final_qc2.rds")
say("DONE")
