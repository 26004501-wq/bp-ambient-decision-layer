# Fourth-cohort CCS analysis: psoriasis GSE162183 (Psor1-3 lesional + Ctrl1-3 healthy
# skin; raw gene-count dense matrix). DecontX + SoupX (reduced) -> pseudobulk DE per
# arm -> ccs_input_PSO_*.csv for correctorCheck.
suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(Seurat); library(decontX)
  library(SoupX); library(DESeq2)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab <- file.path(root, "05_report/tables")
say <- function(..., sep = " ") cat("[psoccs]", format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = sep)
options(error = function() { traceback(3); quit(status = 1, save = "no") })

say("reading dense matrix")
dt <- fread(file.path(root, "02_public_data/GSE162183/GSE162183_Raw_gene_counts_matrix.tab.gz"),
            sep = "\t", header = TRUE, data.table = FALSE, nThread = 4)
genes <- dt[, 1]
cells <- colnames(dt)[-1]
grp <- sub("_.*$", "", cells)                       # Psor1..3 / Ctrl1..3
group <- ifelse(startsWith(grp, "Psor"), "PSO", "HC")
m <- as.matrix(dt[, -1]); rm(dt); gc(FALSE)
storage.mode(m) <- "integer"
m <- Matrix(m, sparse = TRUE); dimnames(m) <- list(genes, cells)
keep_c <- Matrix::colSums(m > 0) >= 200
keep_g <- Matrix::rowSums(m > 0) >= 3
m <- m[keep_g, keep_c]; grp <- grp[keep_c]
group <- group[keep_c]
say("after QC cells=", ncol(m), " genes=", nrow(m), sep = "")

o <- CreateSeuratObject(counts = m, meta.data = data.frame(group = group, row.names = colnames(m)))
o <- NormalizeData(o, verbose = FALSE)
o <- FindVariableFeatures(o, nfeatures = 2000, verbose = FALSE)
o <- ScaleData(o, verbose = FALSE)
o <- RunPCA(o, npcs = 20, verbose = FALSE)
o <- FindNeighbors(o, dims = 1:20, verbose = FALSE)
o <- FindClusters(o, resolution = 0.6, verbose = FALSE)
markers <- list(
  keratinocyte = c("KRT1", "KRT5", "KRT10", "KRT14", "KRT6A", "KRT16", "KRT17"),
  fibroblast   = c("COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRA"),
  immune       = c("PTPRC", "CD3D", "CD2", "LYZ", "CD68", "MS4A1"),
  endothelial  = c("PECAM1", "VWF", "CDH5"))
for (nm in names(markers)) o <- AddModuleScore(o, features = list(intersect(markers[[nm]], rownames(o))), name = nm)
sm <- as.data.frame(o@meta.data[, grep("^keratinocyte1|^fibroblast1|^immune1|^endothelial1", names(o@meta.data)), drop = FALSE])
colnames(sm) <- names(markers)
coarse <- colnames(sm)[max.col(as.matrix(sm), ties.method = "first")]
say("coarse counts:"); print(table(coarse))

cnt <- GetAssayData(o, "RNA", "counts")
meta <- data.table(cell_id = colnames(cnt), group = group, coarse = coarse)

say("DecontX")
set.seed(42)
dx <- decontX::decontX(x = cnt, z = as.character(coarse), maxIter = 300, verbose = FALSE)
dx_counts <- dx$decontXcounts; dx_counts@x <- round(dx_counts@x)
if (is.null(colnames(dx_counts))) colnames(dx_counts) <- colnames(cnt)
rm(dx); gc(FALSE)

say("SoupX reduced mode")
sc <- SoupX::SoupChannel(tod = cnt, toc = cnt, calcSoupProfile = FALSE)
tot2 <- Matrix::rowSums(cnt); prof <- tot2 / sum(tot2); prof[is.na(prof)] <- 0
sc$soupProfile <- data.frame(est = prof, counts = as.numeric(tot2))
sc <- SoupX::setClusters(sc, as.character(coarse))
# autoEstCont finds no non-expressing cells in this small 3+3 cohort (0
# independent estimates); SoupX FAQ fallback: manually set the contamination
# fraction to a literature-typical 5% and state this in the manuscript.
sc <- SoupX::setContaminationFraction(sc, 0.05)
say("SoupX rho: manually set to 0.05 (autoEstCont unstable in 3+3 cohort)", sep = "")
sx <- SoupX::adjustCounts(sc, method = "subtraction", roundToInt = TRUE, verbose = 1)
rm(sc); gc(FALSE)

de_pb <- function(m, ct_name, meta) {
  idx <- which(meta$coarse == ct_name & meta$group %in% c("PSO", "HC"))
  mm <- m[, idx, drop = FALSE]
  key_all <- paste(sub("_.*$", "", meta$cell_id[idx]), ct_name, sep = "|")
  key <- unique(key_all)
  g_all <- meta$group[idx]
  pd <- data.frame(group = sapply(key, function(k) g_all[match(k, key_all)][1]),
                   row.names = key, stringsAsFactors = FALSE)
  pp <- Matrix::Matrix(0, nrow(mm), length(key), sparse = TRUE,
                       dimnames = list(rownames(mm), key))
  for (i in seq_along(key)) pp[, i] <- Matrix::rowSums(mm[, key_all == key[i], drop = FALSE])
  pp <- pp[Matrix::rowSums(pp) >= 10, , drop = FALSE]
  dd <- data.frame(group = factor(pd$group, levels = c("HC", "PSO")))
  dds <- DESeqDataSetFromMatrix(as.matrix(round(pp)), dd, design = ~ group)
  dds <- suppressWarnings(suppressMessages(DESeq(dds, quiet = TRUE)))
  rr <- suppressMessages(results(dds, contrast = c("group", "PSO", "HC")))
  data.frame(gene = rownames(rr), log2FoldChange = as.numeric(rr$log2FoldChange),
             padj = as.numeric(rr$padj))
}
for (ct_name in c("keratinocyte", "fibroblast")) {
  say("DE arms: ", ct_name, sep = "")
  a_raw <- de_pb(cnt, ct_name, meta)
  a_dx  <- de_pb(dx_counts, ct_name, meta)
  a_sx  <- de_pb(sx, ct_name, meta)
  fwrite(a_raw, file.path(tab, sprintf("ccs_input_PSO_%s_raw.csv", ct_name)))
  fwrite(a_dx,  file.path(tab, sprintf("ccs_input_PSO_%s_DecontX.csv", ct_name)))
  fwrite(a_sx,  file.path(tab, sprintf("ccs_input_PSO_%s_SoupX.csv", ct_name)))
  sig <- a_raw$gene[!is.na(a_raw$padj) & a_raw$padj < 0.05]
  say(ct_name, " raw sig=", length(sig), sep = "")
}
say("DONE")
