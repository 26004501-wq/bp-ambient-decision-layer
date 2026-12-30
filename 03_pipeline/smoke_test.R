# Fast smoke test of Seurat API compatibility using one public sample.
suppressPackageStartupMessages({
  library(Seurat); library(harmony); library(dplyr); library(ggplot2)
  library(GSVA); library(CellChat); library(ConsensusClusterPlus)
})
p <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project/02_public_data/unzipped/BP4_skin"
cat("Seurat", as.character(packageVersion("Seurat")), "\n")
counts <- Read10X(p)
cat("dim:", nrow(counts), "x", ncol(counts), "\n")
cat("first genes:", head(rownames(counts), 5), "\n")
obj <- CreateSeuratObject(counts = counts, min.cells = 3, min.features = 200)
obj$percent.mt <- PercentageFeatureSet(obj, pattern = "^MT-")
obj <- subset(obj, subset = nFeature_RNA >= 200 & nFeature_RNA <= 8000 &
                nCount_RNA >= 500 & percent.mt <= 20)
set.seed(1)
if (ncol(obj) > 3000) obj <- subset(obj, cells = sample(colnames(obj), 3000))
cat("cells after QC:", ncol(obj), "\n")
obj <- NormalizeData(obj) %>% FindVariableFeatures(nfeatures = 2000) %>% ScaleData() %>% RunPCA(npcs = 20, verbose = FALSE)
obj <- RunUMAP(obj, dims = 1:20, verbose = FALSE)
obj <- FindNeighbors(obj, dims = 1:20) %>% FindClusters(resolution = 0.8, verbose = FALSE)
cat("clusters:", length(unique(obj$seurat_clusters)), "\n")
obj <- AddModuleScore(obj, features = list(c("KRT1","KRT10","KRT14","KRT5")), name = "SCORE_KC", ctrl = 5)
cat("module score range:", round(range(obj$SCORE_KC1), 2), "\n")
cat("SMOKE TEST OK\n")
