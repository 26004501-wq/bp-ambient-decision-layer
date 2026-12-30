#!/usr/bin/env Rscript
# =============================================================================
# BP single-cell analysis pipeline
# Input : sample sheet with matrix_dir (10x filtered_feature_bc_matrix or h5)
# Output: QC tables, integrated Seurat object, annotation, DE, enrichment,
#         cell-cell communication, trajectory (optional), endotype scores
# Usage : Rscript run_pipeline.R /path/to/sample_sheet.csv /path/to/output_dir
# =============================================================================
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(harmony); library(dplyr)
  library(ggplot2); library(patchwork); library(data.table); library(tibble)
  library(tidyr); library(matrixStats); library(clusterProfiler)
  library(org.Hs.eg.db); library(GSVA); library(msigdbr); library(DESeq2)
  library(ConsensusClusterPlus); library(ggpubr); library(ComplexHeatmap)
  library(circlize); library(RColorBrewer); library(grDevices)
})

args <- commandArgs(trailingOnly = TRUE)
sheet_path <- if (length(args) >= 1) args[1] else stop("Usage: Rscript run_pipeline.R <sample_sheet.csv> <out_dir>")
out_dir   <- if (length(args) >= 2) args[2] else dirname(sheet_path)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
res_dir <- file.path(out_dir, "results"); fig_dir <- file.path(out_dir, "figures")
dir.create(res_dir, showWarnings = FALSE); dir.create(fig_dir, showWarnings = FALSE)

LOG <- file.path(out_dir, "pipeline.log")
con <- file(LOG, open = "wt")
sink(con, split = TRUE); sink(con, type = "message")
say <- function(...) cat("[", format(Sys.time(), "%H:%M:%S"), "] ", ..., "\n", sep = "")
say("Pipeline start | Seurat ", as.character(packageVersion("Seurat")),
    " | harmony ", as.character(packageVersion("harmony")))

# ---------------------------------------------------------------------------
# Parameters (edit here or pass via environment variables)
# ---------------------------------------------------------------------------
PAR <- list(
  min_genes   = 200L,
  max_genes   = 8000L,
  min_umi     = 500L,
  max_mt      = 20,
  max_cells_per_sample = as.integer(Sys.getenv("BP_MAX_CELLS", "3000")),
  n_hvg       = 2000L,
  n_pca       = 30L,
  resolution  = 0.8,
  seed        = 42L
)
set.seed(PAR$seed)
say("Parameters: ", paste(names(PAR), unlist(PAR), sep = "=", collapse = "; "))

sheet <- fread(sheet_path, data.table = FALSE)
needed <- c("sample_id", "patient_id", "group", "compartment", "matrix_dir")
stopifnot(all(needed %in% colnames(sheet)))
say("Samples in sheet: ", nrow(sheet))

# ---------------------------------------------------------------------------
# 1. Read, QC, filter each sample
# ---------------------------------------------------------------------------
qc_rows <- list(); objects <- list()
for (i in seq_len(nrow(sheet))) {
  s <- sheet[i, ]
  say("Reading ", s$sample_id, " from ", s$matrix_dir)
  if (!dir.exists(s$matrix_dir)) stop("Missing matrix dir: ", s$matrix_dir)
  counts <- Seurat::Read10X(s$matrix_dir)
  if (is.null(counts)) stop("Read10X returned NULL for ", s$sample_id)
  obj <- CreateSeuratObject(counts = counts, project = s$sample_id,
                            min.cells = 3, min.features = PAR$min_genes)
  obj$percent.mt <- PercentageFeatureSet(obj, pattern = "^MT-")
  obj$percent.rb <- PercentageFeatureSet(obj, pattern = "^RP[SL]")
  obj$sample_id <- s$sample_id
  obj$patient_id <- s$patient_id
  obj$group <- s$group
  obj$compartment <- s$compartment
  for (cc in intersect(colnames(s), c("timepoint", "treatment", "response", "batch",
                                      "bpdai", "anti_bp180", "anti_bp230", "eos_count"))) {
    obj[[cc]] <- s[[cc]]
  }
  pre <- ncol(obj)
  obj <- subset(obj, subset = nFeature_RNA >= PAR$min_genes & nFeature_RNA <= PAR$max_genes &
                  nCount_RNA >= PAR$min_umi & percent.mt <= PAR$max_mt)
  post <- ncol(obj)
  if (post > PAR$max_cells_per_sample) {
    set.seed(PAR$seed + i)
    obj <- subset(obj, cells = sample(colnames(obj), PAR$max_cells_per_sample))
    post <- ncol(obj)
  }
  qc_rows[[s$sample_id]] <- data.frame(
    sample_id = s$sample_id, patient_id = s$patient_id, group = s$group,
    compartment = s$compartment, cells_raw = pre, cells_qc = post,
    frac_retained = round(post / max(pre, 1), 3),
    median_genes = median(obj$nFeature_RNA), median_umi = median(obj$nCount_RNA),
    median_mt = round(median(obj$percent.mt), 2), stringsAsFactors = FALSE)
  objects[[s$sample_id]] <- obj
  rm(counts); gc(verbose = FALSE)
}
qc <- do.call(rbind, qc_rows)
fwrite(qc, file.path(res_dir, "qc_per_sample.csv"))
say("Total cells after QC/downsampling: ", sum(qc$cells_qc))

# QC figure
p1 <- ggplot(qc, aes(x = reorder(sample_id, frac_retained), y = frac_retained, fill = group)) +
  geom_bar(stat = "identity") + coord_flip() + theme_bw() +
  labs(title = "Per-sample QC retention", x = NULL, y = "Fraction retained") +
  theme(axis.text.y = element_text(size = 6))
ggsave(file.path(fig_dir, "qc_retention.pdf"), p1, width = 8, height = 7)
ggsave(file.path(fig_dir, "qc_retention.png"), p1, width = 8, height = 7, dpi = 120)

# ---------------------------------------------------------------------------
# 2. Merge + normalize + HVG + PCA + Harmony + UMAP + clusters
# ---------------------------------------------------------------------------
say("Merging samples...")
merged <- merge(objects[[1]], objects[-1], merge.data = TRUE)
# merge.data=TRUE keeps per-sample count layers in Assay5; join them so that
# downstream GetAssayData() works with a single `counts` layer.
merged[["RNA"]] <- SeuratObject::JoinLayers(merged[["RNA"]])
rm(objects); gc(verbose = FALSE)
merged <- NormalizeData(merged, normalization.method = "LogNormalize", scale.factor = 1e4)
merged <- FindVariableFeatures(merged, selection.method = "vst", nfeatures = PAR$n_hvg)
merged <- ScaleData(merged, vars.to.regress = "percent.mt")
merged <- RunPCA(merged, npcs = PAR$n_pca, verbose = FALSE)
say("Running Harmony integration (batch = sample_id)...")
merged <- RunHarmony(merged, group.by.vars = "sample_id", reduction.use = "pca",
                     dims.use = 1:PAR$n_pca, reduction.save = "harmony", verbose = FALSE)
merged <- RunUMAP(merged, reduction = "harmony", dims = 1:PAR$n_pca,
                  min.dist = 0.3, seed.use = PAR$seed, verbose = FALSE)
merged <- FindNeighbors(merged, reduction = "harmony", dims = 1:PAR$n_pca)
merged <- FindClusters(merged, resolution = PAR$resolution, algorithm = 1, verbose = FALSE)

p2 <- DimPlot(merged, reduction = "umap", group.by = "sample_id", label = FALSE, pt.size = 0.2) +
  theme(legend.position = "none") + ggtitle("UMAP by sample")
p3 <- DimPlot(merged, reduction = "umap", group.by = "seurat_clusters", label = TRUE, pt.size = 0.2) +
  theme(legend.position = "none") + ggtitle("UMAP by cluster")
ggsave(file.path(fig_dir, "umap_sample.pdf"), p2, width = 7, height = 6)
ggsave(file.path(fig_dir, "umap_cluster.pdf"), p3, width = 7, height = 6)
ggsave(file.path(fig_dir, "umap_cluster.png"), p3, width = 7, height = 6, dpi = 120)

# ---------------------------------------------------------------------------
# 3. Marker-based annotation
# ---------------------------------------------------------------------------
marker_set <- list(
  Keratinocyte = c("KRT1","KRT10","KRT14","KRT5","KRT6A","KRT16"),
  Fibroblast   = c("COL1A1","COL1A2","COL3A1","DCN","LUM","PDGFRA"),
  Endothelial  = c("PECAM1","VWF","CDH5","CLDN5"),
  Mast         = c("TPSAB1","TPSB2","CPA3","MS4A2","KIT"),
  Neutrophil   = c("FCGR3B","S100A8","S100A9","MPO","ELANE"),
  Eosinophil   = c("EPX","PRG2","CLC","RNASE2","RNASE3"),
  Basophil     = c("MS4A2","IL3RA","GATA2","FCER1A"),
  Macrophage_DC= c("LYZ","CD68","FCGR3A","CD1C","CST3","LST1","FCN1","C1QA"),
  B_cell       = c("MS4A1","CD79A","CD79B","CD19","IGHM"),
  Plasma_cell  = c("MZB1","DERL3","JCHAIN","XBP1"),
  CD4_T        = c("CD3D","CD3E","CD4","IL7R","CCR7"),
  CD8_T        = c("CD3D","CD3E","CD8A","CD8B","GZMK","GZMB"),
  NK           = c("NCAM1","GNLY","NKG7","KLRD1","FCGR3A")
)
for (nm in names(marker_set)) {
  merged <- AddModuleScore(merged, features = list(marker_set[[nm]]), name = paste0("SCORE_", nm),
                           ctrl = 5)
}
score_cols <- grep("^SCORE_", colnames(merged@meta.data), value = TRUE)
scores <- do.call(cbind, lapply(score_cols, function(cn) {
  v <- merged@meta.data[[cn]]
  tapply(v, merged@active.ident, mean)
}))
colnames(scores) <- gsub("[0-9]+$", "", gsub("^SCORE_", "", score_cols))
annotation <- apply(scores, 1, function(x) names(x)[which.max(x)])
cid <- as.character(merged@active.ident)
merged$celltype <- unname(annotation[match(cid, names(annotation))])
write.csv(scores, file.path(res_dir, "cluster_marker_scores.csv"))
write.csv(data.frame(cluster = names(annotation), celltype = unname(annotation)),
          file.path(res_dir, "cluster_annotation.csv"), row.names = FALSE)
say("Annotation:\n", paste(capture.output(print(table(merged$celltype))), collapse = "\n"))

p4 <- DotPlot(merged, features = unique(unlist(marker_set)), group.by = "celltype",
              dot.scale = 5) + RotatedAxis() +
  theme_bw() + labs(title = "Canonical markers by annotated cell type")
ggsave(file.path(fig_dir, "marker_dotplot.pdf"), p4, width = 14, height = 8)
ggsave(file.path(fig_dir, "marker_dotplot.png"), p4, width = 14, height = 8, dpi = 120)
p5 <- DimPlot(merged, reduction = "umap", group.by = "celltype", label = TRUE, pt.size = 0.2) +
  theme(legend.position = "none") + ggtitle("UMAP by cell type")
ggsave(file.path(fig_dir, "umap_celltype.pdf"), p5, width = 7, height = 6)
ggsave(file.path(fig_dir, "umap_celltype.png"), p5, width = 7, height = 6, dpi = 120)

# Proportion table (per sample and per patient-compartment)
prop_s <- as.data.frame(table(merged$sample_id, merged$celltype))
colnames(prop_s) <- c("sample_id", "celltype", "n")
prop_s <- prop_s %>% group_by(sample_id) %>% mutate(frac = n / sum(n)) %>% ungroup()
prop_s <- left_join(prop_s, unique(sheet[, c("sample_id", "group", "compartment", "patient_id")]), by = "sample_id")
fwrite(prop_s, file.path(res_dir, "cell_proportions.csv"))
p6 <- ggplot(prop_s, aes(x = sample_id, y = frac, fill = celltype)) +
  geom_bar(stat = "identity") + coord_flip() + theme_bw() +
  labs(title = "Cell-type composition by sample", x = NULL, y = "Fraction") +
  theme(axis.text.y = element_text(size = 6))
ggsave(file.path(fig_dir, "cell_proportions.pdf"), p6, width = 9, height = 8)
ggsave(file.path(fig_dir, "cell_proportions.png"), p6, width = 9, height = 8, dpi = 120)

# Patient-level proportion test (BP vs HC) within each compartment
prop_pat <- prop_s %>%
  group_by(patient_id, group, compartment, celltype) %>%
  summarise(frac = mean(frac), .groups = "drop")
prop_test <- list()
for (cm in unique(prop_pat$compartment)) {
  for (cty in unique(prop_pat$celltype)) {
    d <- prop_pat %>% filter(compartment == cm, celltype == cty, group %in% c("BP", "HC"))
    a <- d$frac[d$group == "BP"]; b <- d$frac[d$group == "HC"]
    if (length(a) >= 3 && length(b) >= 3) {
      prop_test[[paste(cm, cty, sep = "__")]] <- data.frame(
        compartment = cm, celltype = cty, n_BP = length(a), n_HC = length(b),
        mean_BP = mean(a), mean_HC = mean(b),
        log2FC = log2((mean(a) + 1e-4) / (mean(b) + 1e-4)),
        p = wilcox.test(a, b)$p.value)
    }
  }
}
if (length(prop_test) > 0) {
  pt <- do.call(rbind, prop_test)
  pt$q <- p.adjust(pt$p, method = "BH")
  fwrite(pt[order(pt$q), ], file.path(res_dir, "proportion_tests.csv"))
  say("Proportion tests: ", nrow(pt), " comparisons; FDR<0.05: ", sum(pt$q < 0.05))
}

saveRDS(merged, file.path(res_dir, "seurat_integrated.rds"))
say("Integrated object saved.")

# ---------------------------------------------------------------------------
# 4. Pseudobulk differential expression (patient-level, BP vs HC per compartment)
# ---------------------------------------------------------------------------
say("Pseudobulk DE per cell type and compartment...")
meta <- merged@meta.data
meta$group <- as.character(meta$group)
meta$group_key <- paste(meta$patient_id, meta$group, meta$compartment, meta$celltype, sep = "|")
merged$group_key <- meta$group_key
pb <- AggregateExpression(merged, group.by = "group_key",
                          assays = "RNA", return.seurat = FALSE)$RNA
key_parts <- do.call(rbind, strsplit(colnames(pb), "\\|", fixed = FALSE))
pbid <- key_parts[, 1]
grp  <- key_parts[, 2]
comp <- key_parts[, 3]
ct   <- key_parts[, 4]
rm(meta)

de_res <- list()
for (cty in unique(ct)) {
  for (cm in unique(comp[!is.na(comp)])) {
    idx <- which(ct == cty & comp == cm & grp %in% c("BP", "HC"))
    if (length(idx) < 4) next
    cnt <- pb[, idx, drop = FALSE]
    coldat <- data.frame(group = factor(grp[idx], levels = c("BP", "HC")))
    rownames(coldat) <- colnames(cnt)
    if (nlevels(droplevels(coldat$group)) < 2) next
    keep <- rowSums(cnt) >= 10
    cnt <- cnt[keep, , drop = FALSE]
    if (nrow(cnt) < 100) next
    tryCatch({
      dds <- DESeqDataSetFromMatrix(countData = round(cnt), colData = coldat, design = ~ group)
      dds <- DESeq(dds, quiet = TRUE)
      res <- results(dds, contrast = c("group", "BP", "HC"), alpha = 0.05)
      df <- as.data.frame(res)
      df$gene <- rownames(df)
      df$celltype <- cty; df$compartment <- cm
      df <- df[order(df$padj), ]
      de_res[[paste(cty, cm, sep = "__")]] <- df
    }, error = function(e) say("DESeq2 failed for ", cty, "/", cm, ": ", conditionMessage(e)))
  }
}
if (length(de_res) > 0) {
  de_all <- do.call(rbind, de_res)
  fwrite(de_all, file.path(res_dir, "pseudobulk_DE.csv"))
  say("DE results: ", nrow(de_all), " rows across ", length(de_res), " comparisons")
  topgenes <- de_all %>% filter(!is.na(padj), padj < 0.05) %>% group_by(celltype, compartment) %>%
    slice_min(padj, n = 15) %>% ungroup()
  fwrite(topgenes, file.path(res_dir, "pseudobulk_DE_top.csv"))
} else {
  say("No DESeq2 comparison with sufficient samples.")
}

# ---------------------------------------------------------------------------
# 5. Pathway scores (GSVA on pseudobulk) + hallmark enrichment
# ---------------------------------------------------------------------------
say("Computing GSVA pathway scores...")
tryCatch({
  hm <- msigdbr(species = "Homo sapiens", category = "H")
  hm_list <- split(hm$gene_symbol, hm$gs_name)
  # map pseudobulk counts to logCPM
  mat <- log2(edgeR::cpm(pb) + 1)
  gsva_scores <- GSVA::gsvaParam(mat, hm_list, kcdf = "Gaussian", minSize = 15, maxSize = 500)
  gsva_res <- GSVA::gsva(gsva_scores, verbose = FALSE)
  fwrite(as.data.frame(t(gsva_res)), file.path(res_dir, "gsva_hallmark_pseudobulk.csv"))
  say("GSVA done: ", nrow(gsva_res), " gene sets x ", ncol(gsva_res), " samples")
}, error = function(e) say("GSVA failed: ", conditionMessage(e)))

# ---------------------------------------------------------------------------
# 6. Cell-cell communication (CellChat, downsampled for runtime)
# ---------------------------------------------------------------------------
say("CellChat analysis (downsampled)...")
tryCatch({
  suppressPackageStartupMessages(library(CellChat))
  set.seed(PAR$seed)
  maxper <- min(400, floor(3000 / length(unique(merged$celltype))))
  cells <- unlist(lapply(split(colnames(merged), merged$celltype),
                         function(x) sample(x, min(length(x), maxper))))
  sub <- subset(merged, cells = cells)
  sub@meta.data$celltype <- as.character(sub$celltype)
  cc <- CellChat::createCellChat(
    object = Seurat::GetAssayData(sub, assay = "RNA", layer = "counts"),
    meta = sub@meta.data, group.by = "celltype")
  cc@DB <- CellChat::CellChatDB.human
  cc <- CellChat::subsetData(cc)
  cc <- CellChat::identifyOverExpressedGenes(cc)
  cc <- CellChat::identifyOverExpressedInteractions(cc)
  cc <- CellChat::computeCommunProb(cc)
  cc <- CellChat::filterCommunication(cc, min.cells = 10)
  cc <- CellChat::computeCommunProbPathway(cc)
  cc <- CellChat::aggregateNet(cc)
  out_cc <- CellChat::subsetCommunication(cc)
  fwrite(as.data.frame(out_cc), file.path(res_dir, "cellchat_communication.csv"))
  # netVisual_circle draws to current device; capture via png for HTML report
  png(file.path(fig_dir, "cellchat_circle.png"), width = 1600, height = 1400, res = 200)
  CellChat::netVisual_circle(cc@net$count, vertex.weight = as.numeric(table(sub$celltype)),
                             weight.scale = TRUE, label.edge = FALSE)
  dev.off()
  saveRDS(cc, file.path(res_dir, "cellchat.rds"))
  say("CellChat done: ", nrow(out_cc), " significant L-R pairs")
}, error = function(e) say("CellChat failed: ", conditionMessage(e)))

# ---------------------------------------------------------------------------
# 7. Endotype scores from cell states (per patient)
# ---------------------------------------------------------------------------
say("Computing per-patient state scores...")
state_sets <- list(
  Th2       = c("IL4","IL13","IL5","CCL17","CCL22","GATA3","STAT6","IL13RA1","CCR4"),
  IFN       = c("IFNG","ISG15","IFI6","IRF7","STAT1","MX1","OAS1"),
  Stress    = c("HSPA1A","HSPA1B","DNAJB1","JUN","FOS","HIF1A","SLC2A1"),
  Matrix    = c("COL1A1","COL3A1","MMP2","MMP9","LOX","ACTA2","FN1"),
  Exhaust   = c("PDCD1","LAG3","HAVCR2","TIGIT","CTLA4","TOX"),
  Eosinophil= c("EPX","PRG2","CLC","RNASE2","RNASE3","IL5RA"),
  Complement= c("C1QA","C1QB","C3","CFB","C5AR1")
)
for (nm in names(state_sets)) {
  merged <- AddModuleScore(merged, features = list(state_sets[[nm]]), name = paste0("STATE_", nm), ctrl = 5)
}
state_cols <- grep("^STATE_", colnames(merged@meta.data), value = TRUE)
pat_state <- merged@meta.data %>%
  group_by(patient_id, group, compartment) %>%
  summarise(across(all_of(state_cols), mean, .names = "{.col}")) %>%
  as.data.frame()
fwrite(pat_state, file.path(res_dir, "patient_state_scores.csv"))

# Correlation with clinical variables when available (numeric, >=50% non-NA)
clin_cols <- intersect(colnames(sheet), c("bpdai", "anti_bp180", "anti_bp230", "eos_count"))
corr_rows <- list()
for (cc in clin_cols) {
  vals <- suppressWarnings(as.numeric(as.character(sheet[[cc]])))
  if (sum(!is.na(vals)) < 0.5 * length(vals)) next
  cmap <- setNames(vals, sheet$patient_id)
  pdat <- pat_state
  pdat[[cc]] <- cmap[pdat$patient_id]
  for (sc in state_cols) {
    ok <- !is.na(pdat[[sc]]) & !is.na(pdat[[cc]])
    if (sum(ok) < 5) next
    ct <- cor.test(pdat[[sc]][ok], pdat[[cc]][ok], method = "spearman")
    corr_rows[[paste(cc, sc, sep = "__")]] <- data.frame(
      clinical = cc, state = sc, n = sum(ok), rho = unname(ct$estimate), p = ct$p.value)
  }
}
if (length(corr_rows) > 0) {
  cr <- do.call(rbind, corr_rows); cr$q <- p.adjust(cr$p, method = "BH")
  fwrite(cr[order(cr$q), ], file.path(res_dir, "clinical_correlations.csv"))
  say("Clinical correlations: ", nrow(cr), " tests; FDR<0.05: ", sum(cr$q < 0.05))
}

# Consensus clustering on skin samples only (if enough patients)
skin <- pat_state %>% filter(grepl("skin", compartment), group == "BP")
if (nrow(skin) >= 8) {
  mat <- as.matrix(skin[, state_cols])
  mat <- scale(mat)
  set.seed(PAR$seed)
  tryCatch({
    cc_res <- ConsensusClusterPlus::ConsensusClusterPlus(
      t(mat), maxK = 3, reps = 200, pItem = 0.8, pFeature = 1,
      clusterAlg = "hc", distance = "euclidean", seed = PAR$seed,
      verbose = FALSE, plot = FALSE, outdir = res_dir)
    k <- 2
    skin$endotype <- paste0("E", cc_res[[k]]$consensusClass)
    fwrite(skin, file.path(res_dir, "endotype_skin.csv"))
    say("Endotype sizes: ", paste(names(table(skin$endotype)), table(skin$endotype),
                                  sep = "=", collapse = "; "))
  }, error = function(e) say("Consensus clustering failed: ", conditionMessage(e)))
}

saveRDS(merged, file.path(res_dir, "seurat_final.rds"))
say("Pipeline finished successfully.")
sink(type = "message"); sink()
