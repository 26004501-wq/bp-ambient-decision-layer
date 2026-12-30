# Paper-oriented reanalysis of public BP single-cell data
# Input: seurat_final.rds from public_pilot (13 samples, Zenodo 10924853)
# Output: figures + tables for manuscript draft
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(pheatmap)
  library(ComplexHeatmap)
  library(circlize)
  library(CellChat)
  library(GSVA)
  library(msigdbr)
  library(edgeR)
})

root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
res_dir <- file.path(root, "04_results/public_pilot/results")
fig_dir <- file.path(root, "05_report/figures")
tab_dir <- file.path(root, "05_report/tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(42)

o <- readRDS(file.path(res_dir, "seurat_final.rds"))
o$comp_group <- factor(paste0(o$group, "-", o$compartment),
                       levels = c("HC-skin", "BP-skin", "BP-blister", "HC-pbmc"))
cols_cg <- c("HC-skin" = "#8DA0CB", "BP-skin" = "#E78AC3",
             "BP-blister" = "#FC8D62", "HC-pbmc" = "#A6D854")

say <- function(...) cat("[paper]", ..., "\n", sep = "")

## ---------------------------------------------------------------- Fig 1
say("Fig 1: UMAP")
p1 <- DimPlot(o, reduction = "umap", group.by = "comp_group", pt.size = 0.08,
              cols = cols_cg, label = TRUE, label.size = 4) +
  theme(legend.position = "none") + ggtitle("Sample compartments")
p2 <- DimPlot(o, reduction = "umap", group.by = "celltype", pt.size = 0.08,
              label = TRUE, label.size = 3.2) +
  theme(legend.position = "none") + ggtitle("Cell types")
fig1 <- p1 | p2
ggsave(file.path(fig_dir, "Fig1_umap.png"), fig1, width = 13, height = 5.8, dpi = 300)
ggsave(file.path(fig_dir, "Fig1_umap.pdf"), fig1, width = 13, height = 5.8)

## ---------------------------------------------------------------- Fig 2
say("Fig 2: composition")
meta <- as.data.frame(o@meta.data)
prop <- meta %>%
  group_by(sample_id, comp_group) %>%
  mutate(n_total = n()) %>%
  group_by(sample_id, comp_group, celltype) %>%
  summarise(n = n(), n_total = first(n_total), .groups = "drop") %>%
  mutate(frac = n / n_total)
fwrite(prop, file.path(tab_dir, "TableS2_cell_fractions.csv"))

ct_levels <- c("Keratinocyte1", "Fibroblast1", "Endothelial1", "Mast1",
               "Macrophage_DC1", "Basophil1", "Eosinophil1", "Neutrophil1",
               "CD4_T1", "CD8_T1", "NK1", "B_cell1", "Plasma_cell1")
ct_present <- intersect(ct_levels, unique(prop$celltype))
fill_cols <- setNames(colorRampPalette(c("#440154", "#21918c", "#fde725"))(length(ct_present)), ct_present)
p2a <- ggplot(prop, aes(x = sample_id, y = frac, fill = celltype)) +
  geom_bar(stat = "identity", width = 0.85) +
  scale_fill_manual(values = fill_cols) +
  facet_grid(~comp_group, scales = "free_x", space = "free_x") +
  labs(y = "Fraction of cells", x = "Sample") +
  theme_bw() + theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 7),
                     strip.text = element_text(size = 9), legend.title = element_blank())
sel_ct <- c("Keratinocyte1", "Fibroblast1", "Macrophage_DC1", "Basophil1",
            "CD4_T1", "CD8_T1", "NK1", "Plasma_cell1")
pp <- prop %>% filter(celltype %in% sel_ct, comp_group %in% c("HC-skin", "BP-skin", "BP-blister"))
p2b <- ggplot(pp, aes(x = comp_group, y = frac, color = comp_group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) +
  geom_jitter(width = 0.18, size = 2) +
  facet_wrap(~celltype, scales = "free_y", nrow = 2) +
  scale_color_manual(values = cols_cg) +
  labs(y = "Cell fraction", x = "") + theme_bw() +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1, size = 8))
fig2 <- p2a / p2b + plot_layout(heights = c(1, 1.05))
ggsave(file.path(fig_dir, "Fig2_composition.png"), fig2, width = 14, height = 11, dpi = 300)
ggsave(file.path(fig_dir, "Fig2_composition.pdf"), fig2, width = 14, height = 11)

## ---------------------------------------------------------------- Fig 3
say("Fig 3: marker dotplot")
features <- list(
  Keratinocyte = c("KRT14", "KRT6A", "KRT16", "CLDN10"),
  Fibroblast = c("COL1A1", "TNC", "CCL26"),
  Endothelial = c("PECAM1", "VWF"),
  Myeloid = c("LYZ", "CD68", "S100A8", "S100A9"),
  Mast = c("TPSAB1", "CPA3"),
  Basophil = c("IL3RA", "GATA2"),
  Tcell = c("CD3D", "CD4", "CD8A"),
  NK = c("NKG7", "GNLY"),
  B_Plasma = c("CD79A", "MS4A1", "MZB1")
)
features <- lapply(features, function(x) intersect(x, rownames(o)))
p3 <- DotPlot(o, features = features, group.by = "celltype", dot.scale = 4) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 8)) +
  labs(title = "Canonical marker expression by annotated cell type")
ggsave(file.path(fig_dir, "Fig3_markers.png"), p3, width = 11, height = 6.5, dpi = 300)
ggsave(file.path(fig_dir, "Fig3_markers.pdf"), p3, width = 11, height = 6.5)

## ---------------------------------------------------------------- Fig 4
say("Fig 4: pseudobulk DE")
de <- fread(file.path(res_dir, "pseudobulk_DE.csv"))
de$group_comp <- paste0(de$celltype, "_", de$compartment)
top <- de %>% filter(!is.na(padj), padj < 0.05) %>%
  group_by(celltype, compartment) %>% slice_min(padj, n = 12) %>% ungroup()
fwrite(top, file.path(tab_dir, "TableS3_top_DE.csv"))
make_volcano <- function(ct) {
  d <- de %>% filter(celltype == ct, compartment == "skin")
  d$sig <- ifelse(!is.na(d$padj) & d$padj < 0.05 & abs(d$log2FoldChange) > 1, "sig", "ns")
  ggplot(d, aes(x = log2FoldChange, y = -log10(pvalue + 1e-300), color = sig)) +
    geom_point(size = 0.6, alpha = 0.6) +
    scale_color_manual(values = c(ns = "#B0B0B0", sig = "#D55E00")) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", size = 0.3) +
    theme_bw() + labs(title = paste0(ct, " (BP vs HC skin)"), x = "log2FC", y = "-log10 P")
}
vol <- lapply(c("Keratinocyte1", "Fibroblast1", "Macrophage_DC1", "Endothelial1"), make_volcano)
fig4a <- Reduce(`|`, vol)
hm_genes <- c("KRT6A", "KRT16", "S100A8", "S100A9", "CCL26", "IFI27", "TNC", "CLDN10", "GZMA", "APOE")
hm_df <- de %>% filter(gene %in% hm_genes, compartment == "skin") %>%
  select(celltype, gene, log2FoldChange) %>%
  pivot_wider(names_from = celltype, values_from = log2FoldChange) %>%
  as.data.frame()
rownames(hm_df) <- hm_df$gene
hm_mat <- as.matrix(hm_df[, -1])
hm_mat[is.na(hm_mat)] <- 0
pheatmap(hm_mat, cluster_rows = FALSE, cluster_cols = TRUE,
         color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
         breaks = seq(-6, 6, length.out = 101), display_numbers = TRUE,
         number_color = "black", fontsize = 8, main = "Selected DE log2FC (BP vs HC skin)")
dev.copy(pdf, file.path(fig_dir, "Fig4b_DE_heatmap.pdf"), width = 8, height = 5); dev.off()
fig4b <- pheatmap::pheatmap(hm_mat, cluster_rows = FALSE, cluster_cols = TRUE,
         color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
         breaks = seq(-6, 6, length.out = 101), display_numbers = TRUE,
         number_color = "black", fontsize = 8, main = "Selected DE log2FC (BP vs HC skin)")
ggsave(file.path(fig_dir, "Fig4a_DE_volcano.png"), fig4a, width = 14, height = 4.5, dpi = 300)
ggsave(file.path(fig_dir, "Fig4a_DE_volcano.pdf"), fig4a, width = 14, height = 4.5)

## ---------------------------------------------------------------- Fig 5
say("Fig 5: GSVA hallmark")
o$group_key <- paste(o$patient_id, o$group, o$compartment, o$celltype, sep = "|")
pb <- Seurat::AggregateExpression(o, group.by = "group_key", assays = "RNA", return.seurat = FALSE)$RNA
mat <- log2(edgeR::cpm(pb) + 1)
hm <- msigdbr(species = "Homo sapiens", category = "H")
hm_list <- split(hm$gene_symbol, hm$gs_name)
gsva_par <- GSVA::gsvaParam(mat, hm_list, kcdf = "Gaussian", minSize = 15, maxSize = 500)
gsva_res <- GSVA::gsva(gsva_par, verbose = FALSE)
gdf <- as.data.frame(t(gsva_res))
meta_key <- unique(Seurat::FetchData(o, vars = c("group_key", "patient_id", "group", "compartment", "celltype")))
rownames(meta_key) <- meta_key$group_key
ann <- meta_key[rownames(gdf), c("group", "compartment", "celltype")]
ann_df <- as.data.frame(ann)
colnames(ann_df) <- c("group", "compartment", "celltype")
write.csv(cbind(group_key = rownames(gdf), gdf, ann_df), file.path(tab_dir, "TableS4_GSVA_scores.csv"), row.names = FALSE)
pw <- intersect(c("HALLMARK_INFLAMMATORY_RESPONSE", "HALLMARK_IL6_JAK_STAT3_SIGNALING",
                  "HALLMARK_INTERFERON_GAMMA_RESPONSE", "HALLMARK_HYPOXIA",
                  "HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_COMPLEMENT",
                  "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
                  "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY", "HALLMARK_ALLOGRAFT_REJECTION"),
                rownames(gsva_res))
ann_colors <- list(group = c(HC = "#8DA0CB", BP = "#E78AC3"),
                   compartment = c(skin = "#E5C494", blister = "#FC8D62", pbmc = "#A6D854"))
pheatmap(gsva_res[pw, , drop = FALSE], annotation_col = ann_df[, c("group", "compartment")],
         annotation_colors = ann_colors, cluster_rows = TRUE, cluster_cols = TRUE,
         color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
         breaks = seq(-1, 1, length.out = 101), fontsize = 7,
         main = "Hallmark pathway scores (pseudobulk GSVA)")
dev.copy(pdf, file.path(fig_dir, "Fig5_GSVA.pdf"), width = 11, height = 7); dev.off()

## ---------------------------------------------------------------- Fig 6
say("Fig 6: CellChat compartment-specific")
run_cc <- function(sub, tag) {
  if (ncol(sub) > 6000) sub <- subset(sub, cells = sample(colnames(sub), 6000))
  cnt <- Seurat::GetAssayData(sub, assay = "RNA", layer = "counts")
  cc <- CellChat::createCellChat(object = cnt, meta = sub@meta.data, group.by = "celltype")
  cc@DB <- CellChat::CellChatDB.human
  cc <- CellChat::subsetData(cc)
  cc <- CellChat::identifyOverExpressedGenes(cc)
  cc <- CellChat::identifyOverExpressedInteractions(cc)
  cc <- CellChat::computeCommunProb(cc)
  cc <- CellChat::filterCommunication(cc, min.cells = 10)
  cc <- CellChat::computeCommunProbPathway(cc)
  cc <- CellChat::aggregateNet(cc)
  out <- CellChat::subsetCommunication(cc)
  saveRDS(cc, file.path(res_dir, paste0("cellchat_", tag, ".rds")))
  fwrite(as.data.frame(out), file.path(tab_dir, paste0("TableS5_cellchat_", tag, ".csv")))
  pdf(file.path(fig_dir, paste0("Fig6_cellchat_circle_", tag, ".pdf")), width = 7, height = 7)
  CellChat::netVisual_circle(cc@net$count, vertex.weight = as.numeric(table(sub$celltype)),
                             weight.scale = TRUE, label.edge = FALSE, title.name = tag)
  dev.off()
  return(as.data.frame(out))
}
cc_blister <- tryCatch(run_cc(subset(o, compartment == "blister"), "blister"), error = function(e) { message("blister CellChat failed: ", conditionMessage(e)); NULL })
cc_skin <- tryCatch(run_cc(subset(o, compartment == "skin" & group == "BP"), "BPskin"), error = function(e) { message("skin CellChat failed: ", conditionMessage(e)); NULL })
if (!is.null(cc_blister) && !is.null(cc_skin)) {
  path_summary <- rbind(
    cc_blister %>% mutate(comp = "blister"),
    cc_skin %>% mutate(comp = "BP skin")) %>%
    group_by(comp, pathway_name) %>% summarise(total_prob = sum(prob, na.rm = TRUE), .groups = "drop")
  fwrite(path_summary, file.path(tab_dir, "TableS6_pathway_communication.csv"))
  top_path <- path_summary %>% group_by(comp) %>% slice_max(total_prob, n = 12) %>% ungroup()
  p6b <- ggplot(top_path, aes(x = reorder(pathway_name, total_prob), y = total_prob, fill = comp)) +
    geom_col(position = "dodge") + coord_flip() + theme_bw() +
    labs(x = "", y = "Sum of communication probability", title = "Top signaling pathways")
  ggsave(file.path(fig_dir, "Fig6_pathway_bar.png"), p6b, width = 9, height = 6, dpi = 300)
  ggsave(file.path(fig_dir, "Fig6_pathway_bar.pdf"), p6b, width = 9, height = 6)
}

## ---------------------------------------------------------------- Fig 7
say("Fig 7: cell-state scores")
state_cols <- grep("^STATE_", colnames(o@meta.data), value = TRUE)
long <- meta %>% select(sample_id, comp_group, all_of(state_cols)) %>%
  pivot_longer(cols = all_of(state_cols), names_to = "state", values_to = "score") %>%
  mutate(state = gsub("^STATE_", "", state))
p7 <- ggplot(long, aes(x = comp_group, y = score, fill = comp_group)) +
  geom_boxplot(alpha = 0.65, outlier.shape = NA) +
  facet_wrap(~state, scales = "free_y", nrow = 2) +
  scale_fill_manual(values = cols_cg) + theme_bw() +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1, size = 8)) +
  labs(x = "", y = "Module score")
ggsave(file.path(fig_dir, "Fig7_state_scores.png"), p7, width = 12, height = 7, dpi = 300)
ggsave(file.path(fig_dir, "Fig7_state_scores.pdf"), p7, width = 12, height = 7)

## ---------------------------------------------------------------- bulk
say("Bulk GSE280619 validation")
bulk_dir <- file.path(root, "02_public_data/bulk")
files <- list.files(bulk_dir, pattern = "genes.results.gz", full.names = TRUE)
read_tpm <- function(f) {
  d <- fread(f, sep = "\t", select = c("gene_id", "TPM"))
  setnames(d, "TPM", basename(f))
  d
}
bulk <- Reduce(function(x, y) merge(x, y, by = "gene_id", all = TRUE), lapply(files, read_tpm))
bulk <- as.data.frame(bulk); rownames(bulk) <- bulk$gene_id; bulk$gene_id <- NULL
bp_cols <- grep("NabBP", colnames(bulk), value = TRUE)
hc_cols <- grep("NabC", colnames(bulk), value = TRUE)
genes <- intersect(c("CXCL16", "IL24", "TGFB1", "IL6", "MMP9", "CCL26", "AREG", "EGFR",
                     "IL13RA1", "S100A8", "S100A9", "KRT6A", "KRT16", "CLDN10"), rownames(bulk))
res_b <- data.frame(gene = genes,
                    mean_BP = rowMeans(log2(bulk[genes, bp_cols, drop = FALSE] + 1)),
                    mean_HC = rowMeans(log2(bulk[genes, hc_cols, drop = FALSE] + 1)))
res_b$log2FC <- res_b$mean_BP - res_b$mean_HC
res_b$p <- sapply(genes, function(g) t.test(log2(bulk[g, bp_cols] + 1), log2(bulk[g, hc_cols] + 1))$p.value)
fwrite(res_b, file.path(tab_dir, "TableS7_bulk_GSE280619.csv"))
pb_plot <- ggplot(res_b, aes(x = reorder(gene, log2FC), y = log2FC)) +
  geom_col(fill = "#4EB3D3") + coord_flip() + theme_bw() +
  labs(x = "", y = "log2FC (BP-IgG vs control IgG)", title = "GSE280619 primary keratinocytes (n=4 vs 4)")
ggsave(file.path(fig_dir, "Fig8_bulk_validation.png"), pb_plot, width = 8, height = 5.5, dpi = 300)
ggsave(file.path(fig_dir, "Fig8_bulk_validation.pdf"), pb_plot, width = 8, height = 5.5)

say("DONE")
