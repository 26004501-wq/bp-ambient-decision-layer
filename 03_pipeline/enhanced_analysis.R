# Enhanced analyses + QC/reproducibility for BP single-cell manuscript
# Uses: edgeR (bulk full DE), clusterProfiler (GO), lme4 (composition), Seurat module scores,
#       scRNA-bulk signature correlation, CellChat compartment comparison, QC figure.
suppressPackageStartupMessages({
  library(data.table); library(edgeR); library(org.Hs.eg.db); library(AnnotationDbi)
  library(ggplot2); library(patchwork); library(lme4); library(Seurat)
  library(clusterProfiler); library(pheatmap); library(dplyr); library(tidyr)
})

root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
res_dir <- file.path(root, "04_results/public_pilot/results")
tab_dir <- file.path(root, "05_report/tables")
fig_dir <- file.path(root, "05_report/figures")
bulk_dir <- file.path(root, "02_public_data/bulk")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(42)
say <- function(...) cat("[enhanced]", ..., "\n", sep = "")

## 1. Bulk full DE with edgeR -------------------------------------------------
say("bulk edgeR DE")
files <- list.files(bulk_dir, pattern = "genes.results.gz", full.names = TRUE)
read_counts <- function(f) {
  d <- fread(f, sep = "\t", select = c("gene_id", "expected_count"))
  setnames(d, "expected_count", basename(f))
  d
}
cnt_list <- lapply(files, read_counts)
cnt <- Reduce(function(x, y) merge(x, y, by = "gene_id", all = TRUE), cnt_list)
cnt <- cnt[, lapply(.SD, function(x) if (is.numeric(x)) sum(x, na.rm = TRUE) else x), by = gene_id]
cnt <- as.data.frame(cnt)
rownames(cnt) <- cnt$gene_id
cnt$gene_id <- NULL
base_ids <- sub("\\..*$", "", rownames(cnt))
symbols <- mapIds(org.Hs.eg.db, keys = base_ids, column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
entrez <- mapIds(org.Hs.eg.db, keys = base_ids, column = "ENTREZID", keytype = "ENSEMBL", multiVals = "first")
genes_df <- data.frame(gene_id = rownames(cnt), ensembl = base_ids,
                       symbol = symbols, entrez = entrez, stringsAsFactors = FALSE)
bp_cols <- grep("NabBP", colnames(cnt), value = TRUE)
hc_cols <- grep("NabC", colnames(cnt), value = TRUE)
group <- factor(c(rep("BP", length(bp_cols)), rep("HC", length(hc_cols))),
                levels = c("HC", "BP"))
y <- DGEList(counts = as.matrix(cnt[, c(hc_cols, bp_cols)]), genes = genes_df)
keep <- rowSums(cpm(y) > 1) >= 2
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y, method = "TMM")
design <- model.matrix(~ group)
y <- estimateDisp(y, design, robust = TRUE)
fit <- glmQLFit(y, design, robust = TRUE)
qlf <- glmQLFTest(fit, coef = "groupBP")
res_bulk <- topTags(qlf, n = Inf)$table
res_bulk$gene_id <- rownames(res_bulk)
fwrite(as.data.frame(res_bulk), file.path(tab_dir, "TableS8_bulk_edgeR_DE.csv"))
say("bulk DE rows", nrow(res_bulk), " sig(FDR<0.05)", sum(res_bulk$FDR < 0.05, na.rm = TRUE))

## 1a. GO BP enrichment (clusterProfiler, offline via org.Hs.eg.db)
de_entrez <- res_bulk$entrez[!is.na(res_bulk$entrez) & res_bulk$FDR < 0.05 & abs(res_bulk$logFC) > 1]
if (length(de_entrez) > 5) {
  ego <- tryCatch(enrichGO(gene = de_entrez, OrgDb = org.Hs.eg.db, keyType = "ENTREZID",
                           ont = "BP", pAdjustMethod = "BH", qvalueCutoff = 0.05,
                           readable = TRUE),
                  error = function(e) NULL)
  if (!is.null(ego)) {
    ego_s <- simplify(ego, cutoff = 0.7, by = "p.adjust", select_fun = min)
    write.csv(as.data.frame(ego_s), file.path(tab_dir, "TableS9_bulk_GO_BP.csv"), row.names = FALSE)
    p <- dotplot(ego_s, showCategory = 15) + ggtitle("GO BP enrichment (bulk BP-IgG vs control)")
    ggsave(file.path(fig_dir, "Fig6C_bulk_GO_dotplot.png"), p, width = 9, height = 7, dpi = 300)
    ggsave(file.path(fig_dir, "Fig6C_bulk_GO_dotplot.pdf"), p, width = 9, height = 7)
  } else say("GO enrichment failed")
} else say("not enough bulk DE genes for GO")

## 1b. Bulk PCA + volcano
tpm_files <- files
read_tpm <- function(f) {
  d <- fread(f, sep = "\t", select = c("gene_id", "TPM"))
  setnames(d, "TPM", basename(f))
  d
}
tpm <- Reduce(function(x, y) merge(x, y, by = "gene_id", all = TRUE), lapply(tpm_files, read_tpm))
tpm <- tpm[, lapply(.SD, function(x) if (is.numeric(x)) sum(x, na.rm = TRUE) else x), by = gene_id]
tpm <- as.data.frame(tpm); rownames(tpm) <- tpm$gene_id; tpm$gene_id <- NULL
lt <- log2(tpm + 1)
keepv <- order(apply(lt, 1, var), decreasing = TRUE)[1:1000]
pc <- prcomp(t(lt[keepv, ]))
pca_df <- data.frame(PC1 = pc$x[, 1], PC2 = pc$x[, 2],
                     group = group, sample = c(hc_cols, bp_cols))
p_pca <- ggplot(pca_df, aes(PC1, PC2, color = group, label = sample)) +
  geom_point(size = 3) + geom_text(vjust = -0.8, size = 3) +
  stat_ellipse(level = 0.9, linewidth = 0.3) + theme_bw() +
  labs(title = "Bulk keratinocyte PCA (top 1000 variable genes)")
ggsave(file.path(fig_dir, "Fig6A_bulk_PCA.png"), p_pca, width = 6, height = 5, dpi = 300)
ggsave(file.path(fig_dir, "Fig6A_bulk_PCA.pdf"), p_pca, width = 6, height = 5)

rb <- as.data.frame(res_bulk)
p_vol <- ggplot(rb, aes(logFC, -log10(PValue + 1e-300))) +
  geom_point(aes(color = ifelse(!is.na(FDR) & FDR < 0.05 & abs(logFC) > 1, "sig", "ns")),
             size = 0.5, alpha = 0.5) +
  scale_color_manual(values = c(ns = "#B0B0B0", sig = "#D55E00"), name = "") +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", linewidth = 0.3) +
  theme_bw() + labs(title = "Bulk keratinocyte DE (BP-IgG vs control)", x = "logFC", y = "-log10 P")
ggsave(file.path(fig_dir, "Fig6B_bulk_volcano.png"), p_vol, width = 6, height = 5, dpi = 300)
ggsave(file.path(fig_dir, "Fig6B_bulk_volcano.pdf"), p_vol, width = 6, height = 5)

## 2. Composition mixed-effects logistic regression --------------------------
say("composition GLMM")
prop <- fread(file.path(tab_dir, "TableS2_cell_fractions.csv"))
prop <- as.data.frame(prop)
cts <- unique(prop$celltype)
res_glmm <- list()
for (ct in cts) {
  d <- subset(prop, celltype == ct & comp_group %in% c("HC-skin", "BP-skin", "BP-blister"))
  if (nrow(d) < 6) next
  d$comp_group <- factor(d$comp_group, levels = c("HC-skin", "BP-skin", "BP-blister"))
  fit <- tryCatch(
    glmer(cbind(n, n_total - n) ~ comp_group + (1 | sample_id),
          family = binomial, data = d, nAGQ = 0),
    error = function(e) {
      tryCatch(glm(cbind(n, n_total - n) ~ comp_group, family = quasibinomial, data = d),
               error = function(e2) NULL)
    })
  if (is.null(fit)) next
  co <- summary(fit)$coefficients
  for (lv in c("comp_groupBP-skin", "comp_groupBP-blister")) {
    if (lv %in% rownames(co)) {
      est <- co[lv, 1]; se <- co[lv, 2]; pv <- co[lv, 4]
      res_glmm[[paste(ct, lv)]] <- data.frame(celltype = ct, contrast = sub("comp_group", "", lv),
                                              logOR = est, OR = exp(est),
                                              CI_low = exp(est - 1.96 * se),
                                              CI_high = exp(est + 1.96 * se), p = pv)
    }
  }
}
glmm_df <- do.call(rbind, res_glmm)
if (!is.null(glmm_df)) {
  glmm_df$padj <- p.adjust(glmm_df$p, method = "BH")
  fwrite(glmm_df, file.path(tab_dir, "TableS10_composition_glmm.csv"))
  p_for <- ggplot(glmm_df, aes(x = OR, y = reorder(paste(celltype, contrast), logOR), color = contrast)) +
    geom_point(size = 2) + geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.2) +
    geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.3) +
    scale_x_log10() + theme_bw() + labs(x = "Odds ratio", y = "", title = "Composition GLMM (HC-skin as reference)")
  ggsave(file.path(fig_dir, "Fig2C_composition_forest.png"), p_for, width = 8, height = 6, dpi = 300)
  ggsave(file.path(fig_dir, "Fig2C_composition_forest.pdf"), p_for, width = 8, height = 6)
}

## 3. Module scores ----------------------------------------------------------
say("module scores")
o <- readRDS(file.path(res_dir, "seurat_final.rds"))
o$comp_group <- factor(paste0(o$group, "-", o$compartment),
                       levels = c("HC-skin", "BP-skin", "BP-blister", "HC-pbmc"))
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
  pivot_longer(cols = all_of(mod_cols), names_to = "module", values_to = "score") %>%
  mutate(module = gsub("^MOD_", "", module))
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
mod_mat <- as.matrix(mod_mean[, -1, drop = FALSE])
pheatmap(mod_mat, cluster_rows = TRUE, cluster_cols = TRUE,
         color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
         fontsize = 7, main = "Module scores by cell type and compartment")
dev.copy(pdf, file.path(fig_dir, "Fig4C_module_scores.pdf"), width = 11, height = 5); dev.off()

## 4. scRNA-bulk keratinocyte signature correlation --------------------------
say("scRNA-bulk correlation")
de_sc <- fread(file.path(res_dir, "pseudobulk_DE.csv"))
k_sc <- de_sc[celltype == "Keratinocyte1" & compartment == "skin"]
k_bulk <- res_bulk[, c("symbol", "logFC", "FDR")]
k_bulk <- as.data.frame(k_bulk)
merged <- merge(as.data.frame(k_sc[, c("gene", "log2FoldChange", "padj")]),
                as.data.frame(k_bulk), by.x = "gene", by.y = "symbol")
merged <- merged[!is.na(merged$gene), ]
ct <- cor.test(merged$log2FoldChange, merged$logFC, method = "spearman", exact = FALSE)
say("scRNA-bulk keratinocyte Spearman rho=", round(ct$estimate, 3), " p=", ct$p.value)
top_sc <- merged[order(-abs(merged$log2FoldChange)), ][1:min(100, nrow(merged)), ]
top_bk <- merged[order(-abs(merged$logFC)), ][1:min(100, nrow(merged)), ]
ov <- length(intersect(top_sc$gene, top_bk$gene))
ov_p <- phyper(ov - 1, nrow(top_bk), nrow(merged) - nrow(top_bk), nrow(top_sc), lower.tail = FALSE)
ov_df <- data.frame(metric = c("n_overlap_genes", "top_sc_n", "top_bulk_n", "spearman_rho", "spearman_p", "overlap_hyper_p"),
                    value = c(nrow(merged), nrow(top_sc), nrow(top_bk), ct$estimate, ct$p.value, ov_p))
fwrite(ov_df, file.path(tab_dir, "TableS11_scRNA_bulk_overlap.csv"))
p_corr <- ggplot(merged, aes(log2FoldChange, logFC)) +
  geom_point(aes(color = ifelse(!is.na(padj) & padj < 0.05 & !is.na(FDR) & FDR < 0.05, "both_sig", "other")),
             size = 1.2, alpha = 0.5) +
  scale_color_manual(values = c(other = "#B0B0B0", both_sig = "#D55E00"), name = "") +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.4, color = "#333333") +
  theme_bw() +
  labs(title = paste0("Keratinocyte signature: scRNA vs bulk\nSpearman rho=", round(ct$estimate, 2),
                      ", p=", signif(ct$p.value, 3)),
       x = "log2FC (BP vs HC skin, scRNA)", y = "logFC (BP-IgG vs control, bulk)")
ggsave(file.path(fig_dir, "Fig6D_scrna_bulk_corr.png"), p_corr, width = 6.5, height = 5.5, dpi = 300)
ggsave(file.path(fig_dir, "Fig6D_scrna_bulk_corr.pdf"), p_corr, width = 6.5, height = 5.5)

## 5. CellChat compartment comparison (manual, robust) -----------------------
say("cellchat compartment comparison")
cc_blister <- fread(file.path(tab_dir, "TableS5_cellchat_blister.csv"))
cc_skin <- fread(file.path(tab_dir, "TableS5_cellchat_BPskin.csv"))
ps <- rbind(
  cc_blister %>% mutate(comp = "blister") %>% group_by(comp, pathway_name) %>% summarise(total_prob = sum(prob, na.rm = TRUE), .groups = "drop"),
  cc_skin %>% mutate(comp = "BP skin") %>% group_by(comp, pathway_name) %>% summarise(total_prob = sum(prob, na.rm = TRUE), .groups = "drop")
)
fwrite(ps, file.path(tab_dir, "TableS6_pathway_communication.csv"))
pw_wide <- pivot_wider(ps, names_from = comp, values_from = total_prob, values_fill = 0) %>%
  mutate(diff = blister - `BP skin`) %>%
  arrange(desc(abs(diff)))
fwrite(pw_wide, file.path(tab_dir, "TableS6b_pathway_diff.csv"))
top_diff <- head(pw_wide, 14)
p_diff <- ggplot(top_diff, aes(x = reorder(pathway_name, diff), y = diff, fill = diff > 0)) +
  geom_col() + coord_flip() + theme_bw() +
  scale_fill_manual(values = c(`TRUE` = "#FC8D62", `FALSE` = "#8DA0CB"), name = "enriched in blister") +
  labs(x = "", y = "Sum communication probability difference (blister - BP skin)",
       title = "Pathway-level communication difference")
ggsave(file.path(fig_dir, "Fig5C_cellchat_pathway_diff.png"), p_diff, width = 8, height = 6, dpi = 300)
ggsave(file.path(fig_dir, "Fig5C_cellchat_pathway_diff.pdf"), p_diff, width = 8, height = 6)
lr_b <- unique(cc_blister$interaction_name)
lr_s <- unique(cc_skin$interaction_name)
lr_stat <- data.frame(compartment = c("blister", "BP skin"),
                      n_unique_LR = c(length(lr_b), length(lr_s)),
                      n_shared_with_other = c(length(intersect(lr_b, lr_s)), length(intersect(lr_b, lr_s))))
fwrite(lr_stat, file.path(tab_dir, "TableS5c_LR_counts.csv"))

## 6. QC figure + ambient proxy ----------------------------------------------
say("QC figure")
qc <- fread(file.path(res_dir, "qc_per_sample.csv"))
qc$comp_group <- paste0(qc$group, "-", qc$compartment)
qc_long <- qc %>%
  select(sample_id, comp_group, median_genes, median_umi, median_mt, frac_retained) %>%
  pivot_longer(cols = -c(sample_id, comp_group), names_to = "metric", values_to = "value")
p_qc <- ggplot(qc_long, aes(x = sample_id, y = value, fill = comp_group)) +
  geom_col(width = 0.8) + facet_wrap(~metric, scales = "free_y", nrow = 2) +
  theme_bw() + theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 6)) +
  scale_fill_manual(values = c("HC-skin" = "#8DA0CB", "BP-skin" = "#E78AC3",
                               "BP-blister" = "#FC8D62", "HC-pbmc" = "#A6D854")) +
  labs(x = "", y = "value", title = "Per-sample QC metrics")
ggsave(file.path(fig_dir, "Fig1B_QC.png"), p_qc, width = 12, height = 6, dpi = 300)
ggsave(file.path(fig_dir, "Fig1B_QC.pdf"), p_qc, width = 12, height = 6)

krt <- intersect(c("KRT6A", "KRT16", "S100A8", "S100A9"), rownames(o))
cnt_mat <- Seurat::GetAssayData(o, assay = "RNA", layer = "counts")
immune_ct <- c("CD4_T1", "CD8_T1", "NK1", "Macrophage_DC1", "B_cell1", "Plasma_cell1", "Basophil1", "Mast1")
amb <- do.call(rbind, lapply(immune_ct, function(ct) {
  cells <- colnames(o)[o$celltype == ct & o$compartment != "pbmc"]
  if (length(cells) < 10) return(NULL)
  sub <- cnt_mat[krt, cells, drop = FALSE]
  frac <- mean(Matrix::colSums(sub) > 0)
  data.frame(celltype = ct, n_cells = length(cells), frac_keratin_positive = frac)
}))
fwrite(amb, file.path(tab_dir, "TableS12_ambient_proxy.csv"))

say("session info saved")
sink(file.path(root, "05_report", "sessionInfo.txt"))
sessionInfo()
sink()
say("DONE")
