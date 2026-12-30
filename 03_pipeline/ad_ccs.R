# Third-cohort CCS analysis: atopic dermatitis, GSE153760 (He et al. 2020-derived
# raw 10x MEX: AD1-8 lesional + HC1-7 healthy skin). Raw integer counts -> DecontX
# + SoupX (reduced mode) -> pseudobulk DE per arm -> CCS via correctorCheck.
# Output: ccs_input_AD*_*.csv (per-arm DE) + TableS60 CCS summary input.
suppressPackageStartupMessages({
  library(Seurat); library(SoupX); library(decontX); library(DESeq2)
  library(Matrix); library(data.table)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab <- file.path(root, "05_report/tables")
ext <- file.path(root, "02_public_data", "GSE153760", "extracted")
say <- function(..., sep = " ") cat("[adccs]", format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = sep)
options(error = function() { traceback(3); quit(status = 1, save = "no") })

GROUP <- c(AD = "AD", HC = "HC")   # sample prefix AD1-8 -> AD; HC1-7 -> HC

say("reading 15 MEX samples")
mats <- list(); meta <- list()
files <- list.files(ext, pattern = "_matrix\\.mtx\\.gz$", full.names = TRUE)
for (f in files) {
  gsm <- sub("_.*$", "", basename(f))
  sid <- sub("^[^_]*_", "", basename(f)); sid <- sub("_matrix\\.mtx\\.gz$", "", sid)
  skey <- sub("_[0-9]+$", "", sid)                    # "AD1" / "HC1"
  grp <- GROUP[sub("[0-9]+$", "", skey)]
  d <- Matrix::readMM(f)
  feats <- as.data.table(read.delim(gzfile(sub("_matrix.mtx.gz", "_features.tsv.gz", f)), header = FALSE))
  bcs <- as.data.table(read.delim(gzfile(sub("_matrix.mtx.gz", "_barcodes.tsv.gz", f)), header = FALSE))
  genes <- if (ncol(feats) >= 2) feats[[2]] else feats[[1]]
  dimnames(d) <- list(as.character(genes), paste(skey, as.character(bcs[[1]]), sep = "_"))
  mats[[skey]] <- d
  meta[[skey]] <- data.table(cell_id = colnames(d), sample = skey, group = grp)
  say(" ", skey, grp, "cells=", ncol(d), "genes=", nrow(d), sep = " ")
}
all_genes <- Reduce(intersect, lapply(mats, rownames))
cnt <- Reduce(Matrix::cbind2, lapply(mats, function(m) m[all_genes, , drop = FALSE]))
meta <- rbindlist(meta)
meta <- meta[match(colnames(cnt), cell_id)]
rm(mats); gc(FALSE)
say("merged: cells=", ncol(cnt), " genes=", nrow(all_genes), sep = "")
ct <- as.character(meta$coarse_type <- NA)
grp <- as.character(meta$group); sid <- as.character(meta$sample)

# coarse annotation by max panel fraction (counts, integer-safe)
KER <- c("KRT1","KRT5","KRT10","KRT14","KRT6A","KRT16")
IMM <- c("PTPRC","CD3D","CD3E","CD2","LYZ","CD68","MS4A1","NKG7")
FIB <- c("COL1A1","COL1A2","DCN","LUM","DPT")
END <- c("PECAM1","VWF","CDH5","AQP1")
gi <- function(g) match(g, rownames(cnt))
psum <- function(v) Matrix::colSums(cnt[gi(v), , drop = FALSE])  # colSums = per-cell panel total
tot <- Matrix::colSums(cnt) + 1e-9
pf <- function(v) as.numeric(psum(v)) / tot
pan <- data.frame(ker = pf(KER), imm = pf(IMM), fib = pf(FIB), end = pf(END))
meta$coarse_type <- c("keratinocyte","immune","fibroblast","endothelial")[max.col(as.matrix(pan))]
meta$coarse_type[is.na(meta$coarse_type)] <- "unknown"
meta$coarse_type <- factor(meta$coarse_type)
say("coarse counts:"); print(table(meta$coarse_type))
say("lengths: ncol(cnt)=", ncol(cnt), " nrow(meta)=", nrow(meta), " nrow(pan)=", nrow(pan), sep = "")

say("DecontX (coarse labels)")
set.seed(42)
dx <- decontX::decontX(x = cnt, z = as.character(meta$coarse_type), maxIter = 300, verbose = FALSE)
dx_counts <- dx$decontXcounts
dx_counts@x <- round(dx_counts@x)
if (is.null(colnames(dx_counts))) colnames(dx_counts) <- colnames(cnt)
rm(dx); gc(FALSE)

say("SoupX reduced mode")
sc <- SoupX::SoupChannel(tod = cnt, toc = cnt, calcSoupProfile = FALSE)
tot2 <- Matrix::rowSums(cnt); prof <- tot2 / sum(tot2); prof[is.na(prof)] <- 0
sc$soupProfile <- data.frame(est = prof, counts = as.numeric(tot2))
sc <- SoupX::setClusters(sc, meta$coarse_type)
sc <- SoupX::autoEstCont(sc, doPlot = FALSE, verbose = TRUE)
say("SoupX rho: ", sc$rho, sep = "")
sx <- SoupX::adjustCounts(sc, method = "subtraction", roundToInt = TRUE, verbose = 1)
rm(sc); gc(FALSE)

de_pseudobulk <- function(m, ct_name, meta, grp, sid) {
  idx <- which(meta$coarse_type == ct_name & grp %in% c("AD", "HC"))
  mm <- m[, idx, drop = FALSE]
  key_all <- paste(sid[idx], ct_name, sep = "|")
  key <- unique(key_all)
  g_all <- grp[idx]
  pd <- data.frame(group = sapply(key, function(k) g_all[match(k, key_all)][1]),
                   row.names = key, stringsAsFactors = FALSE)
  pp <- Matrix::Matrix(0, nrow(mm), length(key), sparse = TRUE,
                       dimnames = list(rownames(mm), key))
  for (i in seq_along(key)) pp[, i] <- Matrix::rowSums(mm[, key_all == key[i], drop = FALSE])
  pp <- pp[Matrix::rowSums(pp) >= 10, , drop = FALSE]
  dd <- data.frame(group = factor(pd$group, levels = c("HC", "AD")))
  dds <- DESeqDataSetFromMatrix(as.matrix(round(pp)), dd, design = ~ group)
  dds <- suppressWarnings(suppressMessages(DESeq(dds, quiet = TRUE)))
  rr <- suppressMessages(results(dds, contrast = c("group", "AD", "HC")))
  data.frame(gene = rownames(rr), log2FoldChange = as.numeric(rr$log2FoldChange),
             padj = as.numeric(rr$padj))
}

for (ct_name in c("keratinocyte", "fibroblast")) {
  say("DE arms: ", ct_name, sep = "")
  a_raw <- de_pseudobulk(cnt, ct_name, meta, grp, sid)
  a_dx  <- de_pseudobulk(dx_counts, ct_name, meta, grp, sid)
  a_sx  <- de_pseudobulk(sx, ct_name, meta, grp, sid)
  fwrite(a_raw, file.path(tab, sprintf("ccs_input_AD_%s_raw.csv", ct_name)))
  fwrite(a_dx,  file.path(tab, sprintf("ccs_input_AD_%s_DecontX.csv", ct_name)))
  fwrite(a_sx,  file.path(tab, sprintf("ccs_input_AD_%s_SoupX.csv", ct_name)))
  sig <- a_raw$gene[!is.na(a_raw$padj) & a_raw$padj < 0.05]
  say(ct_name, " raw sig=", length(sig), " | dx retain=",
      sum(!is.na(a_dx$padj[match(sig, a_dx$gene)]) & a_dx$padj[match(sig, a_dx$gene)] < 0.05, na.rm = TRUE),
      " | sx retain=",
      sum(!is.na(a_sx$padj[match(sig, a_sx$gene)]) & a_sx$padj[match(sig, a_sx$gene)] < 0.05, na.rm = TRUE),
      sep = "")
}
say("DONE")
