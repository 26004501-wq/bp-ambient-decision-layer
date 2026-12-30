# Downstream-task audit beyond differential expression.
#
# Two questions that a Q1 methods benchmark is expected to answer but our v10
# manuscript did not:
#   (i)  COUNT INTEGRITY - do "corrected" matrices only subtract counts, or do
#        they introduce artificial counts?  (Recent cross-tool benchmarks make
#        this a first-class criterion.)
#   (ii) CELL-IDENTITY STABILITY - does correction change which cell type a
#        cell looks like, and do marker rankings survive?  (scCDC and the
#        2026 benchmarks evaluate marker/identity-level downstream effects.)
#
# Arms: raw, DecontX (DECON assay already in the pilot object), SoupX reduced
# mode recomputed with the identical protocol used in soupx_compare.R.
# Outputs: TableS67_count_integrity.csv, TableS68_cell_identity_stability.csv,
#          TableS69_marker_rank_stability.csv

suppressPackageStartupMessages({
  library(Seurat); library(SoupX); library(Matrix); library(data.table)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab <- file.path(root, "05_report/tables")
say <- function(...) cat("[integrity]", format(Sys.time(), "%H:%M:%S"), ..., "\n")
options(error = function() { traceback(3); quit(status = 1, save = "no") })

say("loading pilot object")
o <- readRDS(file.path(root, "04_results/public_pilot/results/seurat_final_qc2.rds"))
cnt <- Seurat::GetAssayData(o, "RNA", "counts")
dx  <- Seurat::GetAssayData(o, "DECON", "counts")
ct  <- as.character(o$celltype)
stopifnot(identical(dim(cnt), dim(dx)), identical(rownames(cnt), rownames(dx)))
say("cells=", ncol(cnt), " genes=", nrow(cnt))

say("recomputing SoupX reduced mode")
sc <- SoupChannel(tod = cnt, toc = cnt, calcSoupProfile = FALSE)
tot <- Matrix::rowSums(cnt)
prof <- tot / sum(tot)
prof[is.na(prof)] <- 0
sc$soupProfile <- data.frame(est = prof, counts = as.numeric(tot))
sc <- setClusters(sc, ct)
sc <- autoEstCont(sc, tfidfMin = 1, soupQuantile = 0.9, doPlot = FALSE, verbose = FALSE)
say("SoupX global rho=", sc$rho)
sx <- adjustCounts(sc, method = "subtraction", roundToInt = TRUE, verbose = 0)
if (is.null(colnames(sx))) colnames(sx) <- colnames(cnt)
stopifnot(identical(dim(cnt), dim(sx)))
rm(sc); gc(FALSE)

## --------------------------------------------------------------------------
## 1. Count integrity
## --------------------------------------------------------------------------
ker_genes <- intersect(c("KRT1","KRT2","KRT5","KRT6A","KRT10","KRT14","KRT16",
                         "KRT17","KRT8","KRT18"), rownames(cnt))
hk_genes  <- intersect(c("ACTB","GAPDH","UBC","RPL13A","TUBB"), rownames(cnt))
imm_genes <- intersect(c("PTPRC","CD3D","LYZ"), rownames(cnt))

integrity_one <- function(raw, cor, label) {
  d <- cor - raw
  d <- Matrix::drop0(d)
  pos <- d@x > 0
  n_pos <- sum(pos)
  sum_pos <- if (n_pos) sum(d@x[pos]) else 0
  cells_pos <- if (n_pos) length(unique(d@j[pos])) else 0
  dp <- d; dp@x <- as.numeric(pos); dp <- Matrix::drop0(dp)
  gene_added <- Matrix::rowSums(dp)
  top_added <- head(names(sort(gene_added, decreasing = TRUE))[seq_len(min(10, sum(gene_added > 0)))], 10)
  fib <- which(ct == "Fibroblast1")
  ker <- which(ct == "Keratinocyte1")
  kp_raw <- sum(raw[ker_genes, fib, drop = FALSE]); kp_cor <- sum(cor[ker_genes, fib, drop = FALSE])
  ip_raw <- sum(raw[imm_genes, ker, drop = FALSE]); ip_cor <- sum(cor[imm_genes, ker, drop = FALSE])
  hk_raw <- sum(raw[hk_genes, ]); hk_cor <- sum(cor[hk_genes, ])
  hk_ret <- as.numeric(hk_cor / as.numeric(hk_raw))
  metrics <- c("raw_total_counts", "corrected_total_counts", "counts_removed",
               "counts_removed_fraction", "counts_added", "counts_added_fraction_of_raw",
               "entries_with_increase", "cells_with_any_increase",
               "genes_with_any_increase", "top_genes_by_added_counts",
               "keratin_panel_counts_in_fibroblasts_raw",
               "keratin_panel_counts_in_fibroblasts_corrected",
               "keratin_panel_retention_in_fibroblasts",
               "immune_panel_counts_in_keratinocytes_raw",
               "immune_panel_counts_in_keratinocytes_corrected",
               "immune_panel_retention_in_keratinocytes",
               "housekeeping_counts_raw", "housekeeping_counts_corrected",
               "housekeeping_retention")
  vals <- c(as.numeric(sum(raw)), as.numeric(sum(cor)),
            as.numeric(sum(raw) - sum(cor)),
            as.numeric((sum(raw) - sum(cor)) / sum(raw)),
            sum_pos, sum_pos / as.numeric(sum(raw)),
            n_pos, cells_pos, sum(gene_added > 0), NA_real_,
            as.numeric(kp_raw), as.numeric(kp_cor), as.numeric(kp_cor / max(kp_raw, 1)),
            as.numeric(ip_raw), as.numeric(ip_cor), as.numeric(ip_cor / max(ip_raw, 1)),
            as.numeric(hk_raw), as.numeric(hk_cor), hk_ret)
  out <- data.frame(corrector = label, metric = metrics, value_numeric = vals,
                    value_text = c(rep(NA_character_, 9), paste(top_added, collapse = ";"),
                                   rep(NA_character_, 9)), stringsAsFactors = FALSE)
  say(label, ": removed=", round(as.numeric(sum(raw) - sum(cor)), 0),
      " added=", sum_pos, " entries_increased=", n_pos,
      " hk_retention=", round(hk_ret, 4))
  out
}
integ <- rbind(integrity_one(cnt, dx, "DecontX"), integrity_one(cnt, sx, "SoupX"))
fwrite(integ, file.path(tab, "TableS67_count_integrity.csv"))

## --------------------------------------------------------------------------
## 2. Cell-identity stability (centroid-based label recovery)
## --------------------------------------------------------------------------
hvgs <- intersect(VariableFeatures(o), rownames(cnt))
if (length(hvgs) < 500) hvgs <- head(rownames(cnt), 2000)
say("using ", length(hvgs), " HVGs for identity scoring")

lognorm <- function(m) {
  cs <- Matrix::colSums(m)
  m <- m %*% Matrix::Diagonal(x = as.numeric(1 / pmax(cs, 1)))
  log1p(m * 1e4)
}
cent <- lognorm(cnt[hvgs, , drop = FALSE])
labs <- unique(ct)
centroids <- sapply(labs, function(z) Matrix::rowMeans(cent[, ct == z, drop = FALSE]))
centroids <- scale(centroids, center = FALSE, scale = sqrt(colSums(centroids^2)))

label_agreement <- function(m, label) {
  z <- lognorm(m[hvgs, , drop = FALSE])
  sim <- as.matrix(Matrix::t(z) %*% centroids)   # cells x celltypes
  ord <- apply(sim, 1, order, decreasing = TRUE)
  pred <- labs[ord[1, ]]
  margin <- sim[cbind(seq_len(nrow(sim)), ord[1, ])] - sim[cbind(seq_len(nrow(sim)), ord[2, ])]
  rows <- list()
  for (z in labs) {
    idx <- ct == z
    rows[[length(rows)+1]] <- data.frame(
      corrector = label, celltype = z, n_cells = sum(idx),
      agreement = mean(pred[idx] == z), mean_margin = mean(margin[idx]),
      stringsAsFactors = FALSE)
  }
  rows[[length(rows)+1]] <- data.frame(
    corrector = label, celltype = "ALL", n_cells = length(ct),
    agreement = mean(pred == ct), mean_margin = mean(margin), stringsAsFactors = FALSE)
  do.call(rbind, rows)
}
ident <- rbind(label_agreement(cnt, "raw (self-check)"),
               label_agreement(dx, "DecontX"),
               label_agreement(sx, "SoupX"))
fwrite(ident, file.path(tab, "TableS68_cell_identity_stability.csv"))
say("identity agreement raw/DecontX/SoupX: ",
    paste(ident$agreement[ident$celltype == "ALL"], collapse = " / "))

## --------------------------------------------------------------------------
## 3. Marker-rank stability (top DE genes from existing pseudobulk tables)
## --------------------------------------------------------------------------
mr <- list()
for (celltype in c("Fibroblast1", "Keratinocyte1")) {
  a <- fread(file.path(tab, sprintf("ccs_input_%s_raw.csv", celltype)))
  b <- fread(file.path(tab, sprintf("ccs_input_%s_DecontX.csv", celltype)))
  c0 <- fread(file.path(tab, sprintf("ccs_input_%s_SoupX.csv", celltype)))
  sig <- a$gene[!is.na(a$padj) & a$padj < 0.05]
  common <- intersect(sig, intersect(b$gene, c0$gene))
  rank_metrics <- function(ref, cor, lab) {
    r1 <- ref$lfc[match(common, ref$gene)]
    r2 <- cor$lfc[match(common, cor$gene)]
    p1 <- ref$padj[match(common, ref$gene)]
    p2 <- cor$padj[match(common, cor$gene)]
    top_ref <- head(ref$gene[order(ref$padj, ref$lfc, decreasing = c(FALSE, TRUE), na.last = TRUE)], 50)
    top_cor <- head(cor$gene[order(cor$padj, cor$lfc, decreasing = c(FALSE, TRUE), na.last = TRUE)], 50)
    data.frame(celltype = celltype, comparison = lab, n_common = length(common),
               lfc_spearman = cor(r1, r2, method = "spearman"),
               top50_jaccard = length(intersect(top_ref, top_cor)) / length(union(top_ref, top_cor)),
               sig_retention = mean(!is.na(p2) & p2 < 0.05), stringsAsFactors = FALSE)
  }
  mr[[length(mr)+1]] <- rank_metrics(a, b, "raw vs DecontX")
  mr[[length(mr)+1]] <- rank_metrics(a, c0, "raw vs SoupX")
}
fwrite(do.call(rbind, mr), file.path(tab, "TableS69_marker_rank_stability.csv"))
say("DONE")
