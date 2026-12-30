suppressPackageStartupMessages({
  library(Seurat); library(data.table); library(dplyr); library(tidyr)
  library(pheatmap); library(GSVA); library(msigdbr); library(edgeR)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
res_dir <- file.path(root, "04_results/public_pilot/results")
tab_dir <- file.path(root, "05_report/tables")
fig_dir <- file.path(root, "05_report/figures")
set.seed(42)

o <- readRDS(file.path(res_dir, "seurat_final.rds"))
o$comp_group <- factor(paste0(o$group, "-", o$compartment),
                       levels = c("HC-skin", "BP-skin", "BP-blister", "HC-pbmc"))

## GSVA heatmap PNG
o$group_key <- paste(o$patient_id, o$group, o$compartment, o$celltype, sep = "|")
pb <- Seurat::AggregateExpression(o, group.by = "group_key", assays = "RNA", return.seurat = FALSE)$RNA
mat <- log2(edgeR::cpm(pb) + 1)
hm <- msigdbr(species = "Homo sapiens", collection = "H")
hm_list <- split(hm$gene_symbol, hm$gs_name)
gsva_par <- GSVA::gsvaParam(mat, hm_list, kcdf = "Gaussian", minSize = 15, maxSize = 500)
gsva_res <- GSVA::gsva(gsva_par, verbose = FALSE)
gdf <- as.data.frame(t(gsva_res))
meta_key <- unique(Seurat::FetchData(o, vars = c("group_key", "patient_id", "group", "compartment", "celltype")))
rownames(meta_key) <- meta_key$group_key
ann <- meta_key[rownames(gdf), c("group", "compartment")]
ann_df <- as.data.frame(ann)
ann_colors <- list(group = c(HC = "#8DA0CB", BP = "#E78AC3"),
                   compartment = c(skin = "#E5C494", blister = "#FC8D62", pbmc = "#A6D854"))
pw <- intersect(c("HALLMARK_INFLAMMATORY_RESPONSE", "HALLMARK_IL6_JAK_STAT3_SIGNALING",
                  "HALLMARK_INTERFERON_GAMMA_RESPONSE", "HALLMARK_HYPOXIA",
                  "HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_COMPLEMENT",
                  "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
                  "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY", "HALLMARK_ALLOGRAFT_REJECTION"),
                rownames(gsva_res))
pheatmap(gsva_res[pw, , drop = FALSE], annotation_col = ann_df[, c("group", "compartment")],
         annotation_colors = ann_colors, cluster_rows = TRUE, cluster_cols = TRUE,
         color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
         breaks = seq(-1, 1, length.out = 101), fontsize = 7,
         main = "Hallmark pathway scores (pseudobulk GSVA)",
         filename = file.path(fig_dir, "Fig5_GSVA.png"), width = 11, height = 7)

## DE heatmap PNG
de <- fread(file.path(res_dir, "pseudobulk_DE.csv"))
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
         number_color = "black", fontsize = 8,
         main = "Selected DE log2FC (BP vs HC skin)",
         filename = file.path(fig_dir, "Fig4b_DE_heatmap.png"), width = 8, height = 5)

## Module scores PNG
sigs <- list(
  Th2 = c("IL4", "IL5", "IL13", "IL31", "TSLP"),
  Cytotoxic = c("GZMB", "GNLY", "PRF1", "NKG7"),
  AntigenPresentation = c("HLA-DRA", "CD74", "HLA-DRB1"),
  Complement = c("C1QA", "C1QB", "C3"),
  ECM = c("COL1A1", "COL3A1", "TNC", "FN1"),
  OxidativeStress = c("SOD2", "MT1E", "MT1H", "MT2A"),
  EpithelialStress = c("KRT6A", "KRT16", "S100A8", "S100A9")
)
sigs <- lapply(sigs, function(x) intersect(x, rownames(o)))
sigs <- sigs[sapply(sigs, length) >= 2]
o <- AddModuleScore(o, features = sigs, name = "MOD_", nbin = 24, ctrl = 50)
mod_cols <- grep("^MOD_", colnames(o@meta.data), value = TRUE)
mod_df <- as.data.frame(o@meta.data[, c("celltype", "comp_group", mod_cols)])
mod_long <- mod_df %>%
  pivot_longer(cols = all_of(mod_cols), names_to = "module", values_to = "score")
mod_names <- names(sigs)
mod_mean <- mod_long %>%
  group_by(module, celltype, comp_group) %>%
  summarise(mean_score = mean(score), .groups = "drop") %>%
  mutate(module_idx = as.integer(gsub("^MOD_", "", module)),
         module = mod_names[module_idx],
         label = paste(comp_group, celltype, sep = "|")) %>%
  select(module, module_idx, label, mean_score) %>%
  pivot_wider(names_from = label, values_from = mean_score) %>%
  select(-module_idx) %>%
  as.data.frame()
rownames(mod_mean) <- mod_mean$module
mod_mat <- as.matrix(mod_mean[, -1])
pheatmap(mod_mat, cluster_rows = TRUE, cluster_cols = TRUE,
         color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
         fontsize = 7, main = "Module scores by cell type and compartment",
         filename = file.path(fig_dir, "Fig4C_module_scores.png"), width = 11, height = 5)
cat("regen done\n")
