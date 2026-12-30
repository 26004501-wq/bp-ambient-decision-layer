# P2-9 S09+S10: HS replication arm -- Kim 2023 gate genes re-tested in two
# INDEPENDENT HS cohorts (GSE175990: HS_1/2/3 + HC; GSE154775: 6 lesional
# units, Epi/Der paired) against the S08 healthy arm (GSE220116 Control01-10,
# same pipeline, cross-study integration disclosed).
#
# Replication question: does the S08 verdict (IL6/IL11/IL24 fibroblast
# program tool-specific; DecontX collapses lfc 7.9-9.8) replicate in
# independent HS cohorts?
#
# Output: TableS92_field_s09s10_hs_replication.csv (+ contamination companions)

suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(decontX); library(SoupX)
  library(DESeq2)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
dirf <- file.path(root, "02_public_data/field_reanalysis")
tab  <- file.path(root, "05_report/tables")
say <- function(..., sep = " ") cat("[s09s10]", format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = sep)
options(error = function() { traceback(3); quit(status = 1, save = "no") })
set.seed(42)

read10x_pair <- function(bx, ft, mx, prefix) {
  m <- Matrix::readMM(mx)
  feat <- fread(ft, header = FALSE)
  bxn <- fread(bx, header = FALSE)
  if (ncol(m) == nrow(bxn) && nrow(m) == nrow(feat)) {
  } else if (nrow(m) == nrow(bxn)) m <- Matrix::t(m)
  rownames(m) <- as.character(feat[[2]])
  colnames(m) <- paste0(prefix, "_", as.character(bxn[[1]]))
  m[!duplicated(rownames(m)), ]
}

mats <- list(); bio_of <- list(); grp_of <- list()
add_lib <- function(m, tag, biopsy, group) {
  mats[[tag]] <<- m; bio_of[[tag]] <<- biopsy; grp_of[[tag]] <<- group
}

## ---- S09 (GSE175990): HS_1/2/3 lesions + HC ---------------------------------
d9 <- file.path(dirf, "gse175990")
for (tag in c("HS_1", "HS_2", "HS_3", "HC")) {
  gsm <- list.files(d9, pattern = paste0("^GSM\\d+_", tag, "\\."))[1]
  gsm <- sub("\\.(barcodes|features|matrix).*$", "", gsm)
  p <- function(ext) file.path(d9, paste0(gsm, ".", ext))
  m <- read10x_pair(p("barcodes.tsv.gz"), p("features.tsv.gz"), p("matrix.mtx.gz"), tag)
  grp <- if (tag == "HC") "H" else "LS"
  add_lib(m, tag, tag, grp)
  say("S09 ", tag, ": ", nrow(m), "x", ncol(m), " (", grp, ")", sep = "")
}

## ---- S10 (GSE154775): 6 lesional units (Epi/Der pairs merged at unit level) --
d10 <- file.path(dirf, "gse154775")
s10 <- list(
  list(tag = "S10_HS1", files = "GSM4679492_HS1", biopsy = "S10_HS1"),
  list(tag = "S10_HS2", files = "GSM4679493_HS2", biopsy = "S10_HS2"),
  list(tag = "S10_181009_Epi", files = "GSM4679494_181009_HS_lesional_epi", biopsy = "S10_181009"),
  list(tag = "S10_181009_Der", files = "GSM4679495_181009_HS_lesional_dermis", biopsy = "S10_181009"),
  list(tag = "S10_190103_Epi", files = "GSM4679496_HSEpi190103", biopsy = "S10_190103"),
  list(tag = "S10_190103_Der", files = "GSM4679497_HSDerm190103", biopsy = "S10_190103"),
  list(tag = "S10_190115_Epi", files = "GSM4679498_HSEpi190115", biopsy = "S10_190115"),
  list(tag = "S10_190115_Der", files = "GSM4679499_HSDerm190115", biopsy = "S10_190115"),
  list(tag = "S10_HS07", files = "GSM4679500_HS_07_2018-06-29", biopsy = "S10_HS07"))
for (s in s10) {
  mx <- file.path(d10, paste0(s$files, ".matrix.mtx.gz"))
  bx <- file.path(d10, paste0(s$files, ".barcodes.tsv.gz"))
  ft <- file.path(d10, paste0(s$files, ".genes.tsv.gz"))
  if (!file.exists(ft)) ft <- file.path(d10, paste0(s$files, ".features.tsv.gz"))
  m <- read10x_pair(bx, ft, mx, s$tag)
  add_lib(m, s$tag, s$biopsy, "LS")
  say("S10 ", s$tag, ": ", nrow(m), "x", ncol(m), sep = "")
}

## ---- S08 healthy arm (already extracted) -------------------------------------
d8 <- file.path(dirf, "gse220116")
for (i in 1:10) {
  s <- sprintf("Control%02d", i)
  gsm <- list.files(d8, pattern = paste0("^GSM\\d+_", s, "_barcodes"))[1]
  gsm <- sub("_(barcodes|features|genes|matrix).*$", "", gsm)
  bx <- file.path(d8, paste0(gsm, "_barcodes.tsv.gz"))
  ft <- file.path(d8, paste0(gsm, "_features.tsv.gz"))
  if (!file.exists(ft)) ft <- file.path(d8, paste0(gsm, "_genes.tsv.gz"))
  mx <- file.path(d8, paste0(gsm, "_matrix.mtx.gz"))
  m <- read10x_pair(bx, ft, mx, paste0("S08_", s))
  add_lib(m, paste0("S08_", s), paste0("S08_", s), "H")
  say("S08 ", s, ": ", nrow(m), "x", ncol(m), sep = "")
}

all_genes <- sort(unique(unlist(lapply(mats, rownames))))
say("union genes:", length(all_genes))
cnt <- do.call(cbind, lapply(mats, function(m) {
  miss <- setdiff(all_genes, rownames(m))
  if (length(miss)) m <- rbind(m, Matrix::sparseMatrix(i = 1, j = 1, x = 0,
      dims = c(length(miss), ncol(m)), dimnames = list(miss, colnames(m))))
  m[all_genes, ]
}))
rm(mats); gc(FALSE)
bio_all <- unlist(bio_of); grp_all <- unlist(grp_of)   # named by library tag
tags <- sub("_[^_]*$", "", colnames(cnt))               # strip trailing barcode
bio <- unname(bio_all[tags]); grp <- unname(grp_all[tags])
stopifnot(!any(is.na(bio)), !any(is.na(grp)))
say("cells:", ncol(cnt), "| LS:", sum(grp == "LS"), " H:", sum(grp == "H"),
    "| units:", length(unique(bid <- bio)))

## ---- QC ----------------------------------------------------------------------
mt <- grepl("^MT-", all_genes)
umi <- as.numeric(Matrix::colSums(cnt))
nfeat <- as.numeric(Matrix::colSums(cnt > 0))
mito <- as.numeric(Matrix::colSums(cnt[mt, , drop = FALSE])) / pmax(umi, 1)
keep <- nfeat >= 200 & nfeat <= 8000 & umi >= 500 & mito <= 0.20
say("QC pass:", sum(keep), "/", ncol(cnt))
cnt <- cnt[, keep, drop = FALSE]; bio <- bio[keep]; grp <- grp[keep]; tags <- tags[keep]
set.seed(42)
# FIX(2026-12-10): split by library tag (computed from colnames prefix), not by
# unique cell barcode -- the old split(seq_len, colnames(cnt)) made every group
# size 1 so the 3,000/library cap never applied.
keep2 <- unlist(lapply(split(seq_len(ncol(cnt)), tags),
                       function(x) if (length(x) > 3000) sample(x, 3000) else x))
cnt <- cnt[, keep2, drop = FALSE]; bio <- bio[keep2]; grp <- grp[keep2]
say("after cap:", ncol(cnt), " cells")

## ---- coarse annotation -------------------------------------------------------
lmat <- cnt; lmat@x <- log1p(lmat@x)
markers <- list(
  Keratinocyte = c("KRT1","KRT5","KRT10","KRT14","KRT6A","KRT16"),
  Fibroblast   = c("COL1A1","COL1A2","DPT","LUM","PDGFRA"),
  Immune       = c("PTPRC","CD3D","CD3E","LYZ","CD68","MS4A1"),
  Endothelial  = c("PECAM1","VWF","CDH5"),
  Melanocyte   = c("MLANA","PMEL","TYRP1","DCT"))
score <- sapply(markers, function(g)
  as.numeric(Matrix::colMeans(lmat[intersect(g, all_genes), , drop = FALSE])))
ct <- colnames(score)[max.col(score, ties.method = "first")]
say("annotation:", paste(names(table(ct)), table(ct), collapse = ", "))

## ---- DecontX + SoupX ---------------------------------------------------------
say("DecontX on ", ncol(cnt), " cells")
z <- decontX::decontX(x = cnt, z = ct, maxIter = 300L, verbose = FALSE)
cor_dx <- z$decontXcounts
cor_dx@x <- round(cor_dx@x); dimnames(cor_dx) <- dimnames(cnt)
dc <- data.table(biopsy = bio, celltype = ct, group = grp,
                 contamination = as.numeric(z$contamination))
sum_ct <- dc[celltype %in% c("Fibroblast", "Keratinocyte"),
             .(mean_contamination = mean(contamination), n = .N), by = .(celltype, group)]
fwrite(dc, file.path(tab, "TableS92_field_s09s10_decontx_per_cell.csv"))
fwrite(sum_ct, file.path(tab, "TableS92_field_s09s10_contamination.csv"))
say("contamination:\n", paste(capture.output(print(sum_ct)), collapse = "\n"), sep = "")

say("SoupX reduced mode")
sc <- SoupChannel(tod = cnt, toc = cnt, calcSoupProfile = FALSE)
tot <- Matrix::rowSums(cnt); prof <- tot / sum(tot); prof[is.na(prof)] <- 0
sc$soupProfile <- data.frame(est = prof, counts = as.numeric(tot))
sc <- setClusters(sc, ct)
rho_used <- NA_real_
sc <- tryCatch({
  sc2 <- autoEstCont(sc, tfidfMin = 1, soupQuantile = 0.9, doPlot = FALSE, verbose = FALSE)
  rho_used <- suppressWarnings(as.numeric(unlist(sc2$fit$rhoEst))[1]); sc2
}, error = function(e) { say("  autoEstCont failed -> rho=0.05"); rho_used <<- 0.05; setCont(sc, 0.05) })
cor_sx <- adjustCounts(sc, method = "subtraction", roundToInt = TRUE, verbose = 0)
dimnames(cor_sx) <- dimnames(cnt)
say("SoupX done; rho=", round(rho_used, 4), sep = "")

## ---- pseudobulk DESeq2 (LS vs H) + gate --------------------------------------
de_one <- function(mat, ctname) {
  idx <- which(ct == ctname)
  if (length(idx) < 8) return(NULL)
  key <- paste0(bio[idx], "_", grp[idx])
  keys <- sort(unique(key))
  B <- Matrix::sparseMatrix(i = seq_along(key), j = match(key, keys),
                            x = 1, dims = c(length(key), length(keys)))
  mm <- as.matrix(mat[, idx, drop = FALSE] %*% B)
  colnames(mm) <- keys
  mm <- mm[Matrix::rowSums(mm) >= 10, , drop = FALSE]
  dd <- data.frame(group = factor(ifelse(grepl("_LS$", colnames(mm)), "LS", "H"),
                                 levels = c("H", "LS")))
  dds <- DESeqDataSetFromMatrix(round(mm), dd, design = ~ group)
  dds <- suppressWarnings(suppressMessages(DESeq(dds, quiet = TRUE)))
  rr <- suppressMessages(results(dds, contrast = c("group", "LS", "H")))
  data.frame(gene = rownames(rr), lfc = as.numeric(rr$log2FoldChange),
             padj = as.numeric(rr$padj))
}
gate_genes <- c("IL6", "IL11", "IL24", "POSTN")
rows <- list()
for (ctname in c("Fibroblast", "Keratinocyte")) {
  a <- de_one(cnt, ctname); b1 <- de_one(cor_dx, ctname); b2 <- de_one(cor_sx, ctname)
  if (is.null(a) || is.null(b1) || is.null(b2)) { say("  ", ctname, ": skipped"); next }
  sig <- a[!is.na(a$padj) & a$padj < 0.05, ]
  say("  ", ctname, ": raw-sig=", nrow(sig), sep = "")
  m1 <- setNames(b1$padj, b1$gene); m2p <- setNames(b2$padj, b2$gene)
  l1 <- setNames(b1$lfc, b1$gene); l2 <- setNames(b2$lfc, b2$gene)
  for (g in gate_genes) {
    r <- sig[sig$gene == g, ]
    if (!nrow(r)) {
      rows[[length(rows) + 1]] <- data.table(claimed_gene = g, our_celltype = ctname,
        raw_lfc = if (g %in% a$gene) round(a$lfc[a$gene == g], 3) else NA,
        raw_padj = if (g %in% a$gene) signif(a$padj[a$gene == g], 3) else NA,
        raw_significant = FALSE, decontx_padj = NA, soupx_padj = NA, CCS = NA,
        gate_class = "not-reproducible-at-step-0",
        note = "not raw-significant in replication cohort (LS vs H)")
      next
    }
    p1 <- m1[g]; p2 <- m2p[g]
    ccs <- sum(c(!is.na(p1) && p1 < 0.05, !is.na(p2) && p2 < 0.05)) / 2
    gc <- if (ccs == 1) "robust" else if (ccs == 0.5) "tool-specific" else "erased"
    rows[[length(rows) + 1]] <- data.table(claimed_gene = g, our_celltype = ctname,
      raw_lfc = round(r$lfc, 3), raw_padj = signif(r$padj, 3), raw_significant = TRUE,
      decontx_padj = signif(p1, 3), soupx_padj = signif(p2, 3), CCS = ccs,
      gate_class = gc,
      note = paste0("lfc DecontX=", round(l1[g], 2), " SoupX=", round(l2[g], 2),
                    "; rho=", round(rho_used, 3),
                    "; replication of S08 (Kim 2023) verdict"))
  }
}
out <- rbindlist(rows, fill = TRUE)
fwrite(out, file.path(tab, "TableS92_field_s09s10_hs_replication.csv"))
say("gate table:\n", paste(capture.output(print(out)), collapse = "\n"), sep = "")
say("DONE")
