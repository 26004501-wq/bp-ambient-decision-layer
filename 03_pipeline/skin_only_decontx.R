# P1 (top-journal path B-6): skin-only DecontX background arm.
#
# Gap addressed: the manuscript's protocol-sensitivity finding (identical HC
# fibroblasts estimated at 0.535 under subset-only background vs 0.051 under
# cohort-wide background) has two data points. The third point -- DecontX run
# on the SAME skin cells with a SKIN-ONLY background (excluding the ~60k
# blood cells that dilute the background estimate) -- closes the loop: if
# skin-only background lands between the two, or shifts retention, the
# "background scope is a pre-analytical variable" claim is fully
# characterised on this cohort.
#
# Design: subset the full-cohort seurat object to skin BP/HC cells (the exact
# cells behind the cached pseudobulk columns), run DecontX (z = celltype,
# maxIter = 300, seed 42), rebuild fibroblast/keratinocyte pseudobulk (must
# reproduce the cached raw pseudobulk exactly -- internal check), then
# DESeq2 raw-vs-corrected stability with the standard >=10-count filter.
# Output: TableS83_skin_only_background.csv (+ contamination comparison).

suppressPackageStartupMessages({
  library(Seurat); library(decontX); library(DESeq2); library(data.table); library(Matrix)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab  <- file.path(root, "05_report/tables")
say <- function(...) cat("[skinonly]", format(Sys.time(), "%H:%M:%S"), ..., "\n")
options(error = function() { traceback(3); quit(status = 1, save = "no") })
set.seed(42)

say("loading full cohort seurat object (2.3 GB)")
o <- readRDS(file.path(root, "04_results/full_cohort/results/seurat_final.rds"))
md <- o@meta.data
sel <- as.character(md$compartment) == "skin" & as.character(md$group) %in% c("BP", "HC")
cnt <- Seurat::GetAssayData(o, "RNA", "counts")[, sel, drop = FALSE]
ct <- as.character(md$celltype[sel]); sid <- as.character(md$sample_id[sel])
grp <- as.character(md$group[sel])
rm(o); gc(FALSE)
say("skin cells:", ncol(cnt), " fib:", sum(ct == "Fibroblast"), " ker:", sum(ct == "Keratinocyte"))

## internal check: rebuild raw pseudobulk and compare with cached matrix ------
pbulk <- function(m) {
  key <- paste(sid, ct, sep = "|")
  keys <- sort(unique(key))
  B <- Matrix::sparseMatrix(i = seq_along(key), j = match(key, keys),
                            x = 1, dims = c(length(key), length(keys)))
  out <- as(m %*% B, "dgCMatrix")   # genes x keys
  colnames(out) <- keys
  out[, order(colnames(out)), drop = FALSE]
}
raw_pb <- pbulk(cnt)
cached <- readRDS(file.path(root, "04_results/full_cohort/qc2/pseudobulk_matrices.rds"))
pb <- cached$pb; pb_dec <- cached$pb_dec; rm(cached); gc(FALSE)
skin_keys <- intersect(colnames(raw_pb), grep("_skin\\|", colnames(pb), value = TRUE))
skin_keys <- grep("(BP|HC).*_skin\\|", skin_keys, value = TRUE)
diff_max <- max(abs(raw_pb[, skin_keys] - as.matrix(pb[, skin_keys])))
say("raw pseudobulk max abs diff vs cached:", diff_max,
    if (diff_max == 0) "(cells verified identical)" else "(MISMATCH -- aborting)")
if (diff_max != 0) quit(status = 1, save = "no")
rm(raw_pb); gc(FALSE)

## DecontX with skin-only background ------------------------------------------
say("running DecontX on skin-only matrix (maxIter=300)")
z <- decontX::decontX(x = cnt, z = ct, maxIter = 300L, verbose = FALSE)
cor <- z$decontXcounts
cor@x <- round(cor@x); dimnames(cor) <- dimnames(cnt)
cont <- as.numeric(z$contamination)
dtc <- data.table(sample_id = sid, celltype = ct, group = grp, contamination = cont)
sum_ct <- dtc[celltype %in% c("Fibroblast", "Keratinocyte"),
              .(mean_contamination = mean(contamination)),
              by = .(celltype, group)]
say("skin-only contamination by type/group:"); print(sum_ct)
fwrite(sum_ct, file.path(tab, "TableS83_skin_only_contamination.csv"))
map <- data.table(metric = c("Keratinocyte_BP", "Keratinocyte_HC",
                             "Fibroblast_BP", "Fibroblast_HC"),
                  celltype = c("Keratinocyte", "Keratinocyte",
                               "Fibroblast", "Fibroblast"),
                  group = c("BP", "HC", "BP", "HC"),
                  full_cohort_background = c(0.084, 0.106, 0.073, 0.051))
cmp <- merge(map, sum_ct, by = c("celltype", "group"))
cmp[, skin_only_background := mean_contamination][, mean_contamination := NULL]
cmp <- cmp[match(map$metric, paste(cmp$celltype, cmp$group, sep = "_"))]
fwrite(cmp[, .(metric, full_cohort_background, skin_only_background)],
       file.path(tab, "TableS83_skin_only_background_comparison.csv"))
say("background comparison:"); print(cmp)

## stability metrics under skin-only correction --------------------------------
cor_pb <- pbulk(cor)                                    # cells -> pseudobulk first
fib_keys <- grep("(BP|HC).*_skin\\|Fibroblast", colnames(pb), value = TRUE)
ker_keys <- grep("(BP|HC).*_skin\\|Keratinocyte", colnames(pb), value = TRUE)
de_one <- function(m, key) {
  key_hc <- key[grepl("^HC", key)]; key_bp <- key[grepl("^BP", key)]
  cols <- c(key_hc, key_bp)
  mm <- as.matrix(m[, cols, drop = FALSE])
  mm <- mm[Matrix::rowSums(mm) >= 10, , drop = FALSE]
  dd <- data.frame(group = factor(c(rep("HC", length(key_hc)), rep("BP", length(key_bp))),
                                  levels = c("HC", "BP")))
  dds <- DESeqDataSetFromMatrix(round(mm), dd, design = ~ group)
  dds <- suppressWarnings(suppressMessages(DESeq(dds, quiet = TRUE)))
  rr <- suppressMessages(results(dds, contrast = c("group", "BP", "HC")))
  data.frame(gene = rownames(rr), lfc = as.numeric(rr$log2FoldChange),
             padj = as.numeric(rr$padj))
}
res <- list()
for (spec in list(list("Fibroblast", fib_keys), list("Keratinocyte", ker_keys))) {
  ctname <- spec[[1]]; keys <- spec[[2]]
  a <- de_one(pb, keys)
  b1 <- de_one(pb_dec, keys)      # cohort-wide background (published arm)
  b2 <- de_one(cor_pb, keys)      # skin-only background (this arm)
  rawsig <- a[!is.na(a$padj) & a$padj < 0.05, ]   # raw-only denominator
  map1 <- setNames(b1$padj, b1$gene); map2 <- setNames(b2$padj, b2$gene)
  p1 <- map1[rawsig$gene]; p2 <- map2[rawsig$gene]
  ret1 <- mean(!is.na(p1) & p1 < 0.05); ret2 <- mean(!is.na(p2) & p2 < 0.05)
  z2 <- merge(a[, c("gene", "lfc")], b2[, c("gene", "lfc")],
              by = "gene", suffixes = c("_raw", "_skinonly"))
  rho <- cor(z2$lfc_raw, z2$lfc_skinonly, method = "spearman", use = "complete.obs")
  res[[length(res) + 1]] <- data.table(
    celltype = ctname, n_raw_significant = nrow(rawsig),
    retention_rawonly = ret2, spearman_rho_skinonly = rho,
    retention_rawonly_fullcohort_background = ret1,
    manuscript_fullcohort_rawonly = if (ctname == "Fibroblast") 724 / 806 else 2506 / 2889,
    denominator = "raw-only (>=10-count universes; absent = not retained)")
}
out <- rbindlist(res)
fwrite(out, file.path(tab, "TableS83_skin_only_background.csv"))
say("stability under skin-only background (raw-only convention):"); print(out)
