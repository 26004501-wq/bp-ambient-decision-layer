# P1-1 (executable part): transferability audit on GSE162183 psoriasis skin.
# No deposited cell-type labels and no empty-droplet matrix: we perform de novo
# clustering, coarse marker-based annotation, and DecontX contamination ranking.
# This is a TRANSFERABILITY AUDIT, not validation of BP biology.
suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(Seurat); library(decontX); library(dplyr)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab <- file.path(root, "05_report/tables")
say <- function(..., sep = " ") cat("[psoriasis]", format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = sep)
set.seed(42)

say("reading dense matrix")
dt <- fread(file.path(root, "02_public_data/GSE162183/GSE162183_Raw_gene_counts_matrix.tab.gz"),
            sep = "\t", header = TRUE, data.table = FALSE, nThread = 4)
genes <- dt[, 1]
cells <- colnames(dt)[-1]
grp <- sub("_.*$", "", cells)
m <- as.matrix(dt[, -1])
rm(dt); gc(FALSE)
storage.mode(m) <- "integer"
m <- Matrix(m, sparse = TRUE)
dimnames(m) <- list(genes, cells)
say("cells=", ncol(m), " genes=", nrow(m), sep = "")

# QC filter: cells with >=200 detected genes, genes detected in >=3 cells
keep_c <- Matrix::colSums(m > 0) >= 200
keep_g <- Matrix::rowSums(m > 0) >= 3
m <- m[keep_g, keep_c]; grp <- grp[keep_c]
say("after QC cells=", ncol(m), " genes=", nrow(m), sep = "")

# Seurat normalization / HVG / PCA / clustering (coarse annotation only)
o <- CreateSeuratObject(counts = m, meta.data = data.frame(group = grp, row.names = cells[keep_c]))
o <- NormalizeData(o, verbose = FALSE)
o <- FindVariableFeatures(o, nfeatures = 2000, verbose = FALSE)
o <- ScaleData(o, verbose = FALSE)
o <- RunPCA(o, npcs = 20, verbose = FALSE)
o <- FindNeighbors(o, dims = 1:20, verbose = FALSE)
o <- FindClusters(o, resolution = 0.6, verbose = FALSE)
say("clusters=", length(unique(o$seurat_clusters)), sep = "")

# Coarse marker scores for annotation
markers <- list(
  keratinocyte = c("KRT1", "KRT5", "KRT10", "KRT14", "KRT6A", "KRT16", "KRT17"),
  fibroblast   = c("COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRA"),
  immune       = c("PTPRC", "CD3D", "CD2", "LYZ", "CD68", "MS4A1"),
  endothelial  = c("PECAM1", "VWF", "CDH5"))
for (nm in names(markers)) o <- AddModuleScore(o, features = list(intersect(markers[[nm]], rownames(o))), name = nm)
score_mat <- as.data.frame(o@meta.data[, grep("^keratinocyte|^fibroblast|^immune|^endothelial", names(o@meta.data)), drop = FALSE])
colnames(score_mat) <- names(markers)
annot <- colnames(score_mat)[max.col(score_mat, ties.method = "first")]
levels_order <- names(markers)
annot <- factor(annot, levels = levels_order)
o$coarse_type <- annot
cnt <- GetAssayData(o, "RNA", "counts")
say("annotation:\n", paste(capture.output(print(table(annot))), collapse = "\n"), sep = "")

# DecontX with coarse labels
say("decontX start")
dx <- decontX::decontX(x = cnt, z = as.character(annot), maxIter = 300, verbose = FALSE)
cont <- as.numeric(dx$contamination)
names(cont) <- colnames(cnt)
rm(dx); gc(FALSE)

res <- data.frame(sample = grp, cell = colnames(cnt), coarse_type = as.character(annot),
                  contamination = cont, stringsAsFactors = FALSE)
rank_tab <- res %>% dplyr::group_by(coarse_type) %>%
  dplyr::summarise(n = dplyr::n(), mean_contamination = mean(contamination),
                   median_contamination = median(contamination), .groups = "drop")
fwrite(as.data.frame(rank_tab), file.path(tab, "TableS42_psoriasis_contamination.csv"))
say("contamination ranking:\n", paste(capture.output(print(rank_tab)), collapse = "\n"), sep = "")

# Compare with BP pilot cell-type ranking (TableS16, skin compartments only)
bp <- fread(file.path(tab, "TableS16_decontx_by_celltype.csv"))
bp_skin <- bp[grepl("skin", comp_group, fixed = TRUE), ]
bp_agg <- bp_skin[, .(mean_contamination = weighted.mean(mean_contamination, n_cells)), by = celltype]
# map coarse labels to nearest BP labels
map <- c(keratinocyte = "Keratinocyte1", fibroblast = "Fibroblast1",
         immune = "Macrophage_DC1", endothelial = "Endothelial1")
common <- intersect(names(map), rank_tab$coarse_type)
x <- bp_agg[match(map[common], celltype), mean_contamination]
y <- rank_tab[match(common, coarse_type), mean_contamination]
rho <- suppressWarnings(cor(x, y, method = "spearman"))
fwrite(data.frame(metric = c("n_celltypes_compared", "spearman_rho",
                             "interpretation"),
                  value = c(length(common), rho,
                            "transferability audit only; not BP validation")),
       file.path(tab, "TableS43_psoriasis_rank_concordance.csv"))
say("rank rho=", round(rho, 3), sep = "")
say("DONE")
