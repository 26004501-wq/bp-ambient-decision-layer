# P2-9 S08: field reanalysis of Kim 2023 HS (GSE220116, PMID 37271319) --
# FULL corrector gate on the original publication's stromal claims.
#
# Claims (abstract):
#   - "IL6 ... was mainly expressed by fibroblasts in HS, which also expressed
#     IL11+ inflammatory fibroblast genes (IL11, IL24, IL6, and POSTN)"
#     -> fibroblast gate: IL6, IL11, IL24, POSTN
#   - "HS dermal tunnel keratinocytes expressed IL17C, IL1A, IL1B, and IL6 ...
#      HS epidermis keratinocytes (IL36G)"
#     -> keratinocyte gate: IL17C, IL1A, IL1B, IL36G (tunnel-KC subset caveat:
#        coarse keratinocyte pool dilutes the tunnel subset)
#
# Data: 36 per-sample 10x MTX (raw counts). Used here: 5 HS LS biopsies
# (01M/02M as Der+Epi pairs, A/B as Total, D as Der+Epi) + 10 healthy controls.
# Psoriasis samples (preTx/postTx) are a separate arm, excluded from this gate.
# Pseudobulk at biopsy level; cap 3,000/library (Der/Epi counted separately).
#
# Output: TableS88_field_s08_gse220116_gate.csv (+ contamination companions)

suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(SoupX); library(decontX)
  library(DESeq2); library(data.table)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
dir  <- file.path(root, "02_public_data/field_reanalysis/gse220116")
tab  <- file.path(root, "05_report/tables")
say <- function(...) cat("[s08]", format(Sys.time(), "%H:%M:%S"), ..., "\n")
options(error = function() { traceback(3); quit(status = 1, save = "no") })
set.seed(42)

## ---- extract needed samples -------------------------------------------------
tarfile <- file.path(root, "02_public_data/field_reanalysis/GSE220116_RAW.tar")
if (!dir.exists(dir)) dir.create(dir)
need <- c("HIS_DIS_01M_LS_Der", "HIS_DIS_01M_LS_Epi", "HIS_DIS_02M_LS_Der",
          "HIS_DIS_02M_LS_Epi", "HIS_DIS_A_LS_Total", "HIS_DIS_B_LS_Total",
          "HIS_DIS_D_LS_Der", "HIS_DIS_D_LS_Epi",
          sprintf("Control%02d", 1:10))   # FIX(2026-12-10): zero-padded names match the deposit (Control01..Control10); paste0("Control",1:10) silently matched only Control10
libs_present <- length(list.files(dir, pattern = "_matrix.mtx.gz$"))
if (libs_present < length(need)) {
  entries <- untar(tarfile, list = TRUE)
  # FIX(2026-12-10): the old entries[sapply(need, ...)] recycled a length-18
  # logical vector over 108 tar entries (wrong extraction); filter per entry
  # against one combined regex instead.
  pat_need <- paste0("_(", paste(need, collapse = "|"), ")_")
  keep_entries <- entries[grepl(pat_need, entries)]
  stopifnot(length(keep_entries) == 3L * length(need))   # barcodes+features+matrix per sample
  untar(tarfile, files = unique(keep_entries), exdir = dir)
  say("extracted", length(unique(keep_entries)), "entries")
} else say("extraction skipped:", libs_present, "matrix files present")

## ---- read 10x per library ----------------------------------------------------
read10x_files <- function(bx, ft, mx) {
  m <- Matrix::readMM(mx)
  feat <- fread(ft, header = FALSE)
  bxn <- fread(bx, header = FALSE)
  if (ncol(m) == nrow(bxn) && nrow(m) == nrow(feat)) {
  } else if (nrow(m) == nrow(bxn)) m <- Matrix::t(m)
  rownames(m) <- as.character(feat[[2]])
  colnames(m) <- as.character(bxn[[1]])
  m
}
libs <- list.files(dir, pattern = "_matrix.mtx.gz$", full.names = TRUE)
libs <- libs[grepl(paste0("(", paste(need, collapse = "|"), ")"), libs)]
say("libraries:", length(libs))

mats <- list(); lib_of <- list()
for (mx in libs) {
  tag <- sub("_matrix.mtx.gz$", "", basename(mx))          # e.g. HIS_DIS_01M_LS_Der
  bx <- sub("matrix.mtx.gz$", "barcodes.tsv.gz", mx)
  ft <- sub("matrix.mtx.gz$", "features.tsv.gz", mx)
  if (!file.exists(ft)) ft <- sub("matrix.mtx.gz$", "genes.tsv.gz", mx)
  if (grepl("HIS_DIS_", tag)) {
    biopsy <- paste0("HS", sub("_(Der|Epi|Total)$", "", sub("^.*?HIS_DIS_", "", tag)))  # HS01M_LS
  } else {
    biopsy <- sub("^GSM\\d+_", "", tag)                    # Control01
  }
  m <- read10x_files(bx, ft, mx)
  colnames(m) <- paste0(tag, "_", colnames(m))              # library-unique barcodes
  m <- m[!duplicated(rownames(m)), ]
  mats[[tag]] <- m
  lib_of[[tag]] <- biopsy
  say("  ", tag, ": ", nrow(m), " genes x ", ncol(m), " cells -> ", biopsy, sep = "")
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
libv <- unlist(lib_of)                                  # named by library tag
lib_of <- unname(libv[sub("_[^_]*$", "", colnames(cnt))])  # strip trailing barcode segment
stopifnot(!any(is.na(lib_of)))
## group: HS biopsies = LS; Control* = H
grp <- ifelse(grepl("^Control", lib_of), "H", "LS")
bid <- lib_of
say("cells:", ncol(cnt), "| biopsies:", length(unique(bid)),
    "| LS:", sum(grp == "LS"), " H:", sum(grp == "H"))

## ---- QC ----------------------------------------------------------------------
mt <- grepl("^MT-", all_genes)
umi <- as.numeric(Matrix::colSums(cnt))
nfeat <- as.numeric(Matrix::colSums(cnt > 0))
mito <- as.numeric(Matrix::colSums(cnt[mt, , drop = FALSE])) / pmax(umi, 1)
keep <- nfeat >= 200 & nfeat <= 8000 & umi >= 500 & mito <= 0.20
say("QC pass:", sum(keep), "/", ncol(cnt))
cnt <- cnt[, keep, drop = FALSE]; lib_of <- lib_of[keep]; grp <- grp[keep]; bid <- bid[keep]
set.seed(42)
keep2 <- unlist(lapply(split(seq_len(ncol(cnt)), sub("_.*$", "", colnames(cnt))),
                       function(x) if (length(x) > 3000) sample(x, 3000) else x))
cnt <- cnt[, keep2, drop = FALSE]
lib_of <- lib_of[keep2]; grp <- grp[keep2]; bid <- bid[keep2]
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
cont <- as.numeric(z$contamination)
dc <- data.table(biopsy = bid, celltype = ct, group = grp, contamination = cont)
sum_ct <- dc[celltype %in% c("Fibroblast", "Keratinocyte"),
             .(mean_contamination = mean(contamination), n = .N), by = .(celltype, group)]
fwrite(dc, file.path(tab, "TableS88_field_s08_decontx_per_cell.csv"))
fwrite(sum_ct, file.path(tab, "TableS88_field_s08_contamination.csv"))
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

## ---- pseudobulk DESeq2 (LS vs H), biopsy-level -------------------------------
de_one <- function(m, ctname) {
  idx <- which(ct == ctname)
  if (length(idx) < 12) return(NULL)
  key <- paste0(bid[idx], "_", grp[idx])
  keys <- sort(unique(key))
  B <- Matrix::sparseMatrix(i = seq_along(key), j = match(key, keys),
                            x = 1, dims = c(length(key), length(keys)))
  mm <- as.matrix(m[, idx, drop = FALSE] %*% B)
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
gate_fib <- c("IL6", "IL11", "IL24", "POSTN")
gate_ker <- c("IL17C", "IL1A", "IL1B", "IL36G")
rows <- list()
for (spec in list(list("Fibroblast", gate_fib), list("Keratinocyte", gate_ker))) {
  ctname <- spec[[1]]; gg <- spec[[2]]
  a <- de_one(cnt, ctname); b1 <- de_one(cor_dx, ctname); b2 <- de_one(cor_sx, ctname)
  if (is.null(a) || is.null(b1) || is.null(b2)) { say("  ", ctname, ": skipped (insufficient)"); next }
  sig <- a[!is.na(a$padj) & a$padj < 0.05, ]
  say("  ", ctname, ": raw-sig=", nrow(sig), sep = "")
  m1 <- setNames(b1$padj, b1$gene); m2 <- setNames(b2$padj, b2$gene)
  l1 <- setNames(b1$lfc, b1$gene); l2 <- setNames(b2$lfc, b2$gene)
  for (g in gg) {
    r <- sig[sig$gene == g, ]
    if (!nrow(r)) {
      rows[[length(rows) + 1]] <- data.table(claimed_gene = g, our_celltype = ctname,
        raw_lfc = if (g %in% a$gene) round(a$lfc[a$gene == g], 3) else NA,
        raw_padj = if (g %in% a$gene) signif(a$padj[a$gene == g], 3) else NA,
        raw_significant = FALSE, decontx_padj = NA, soupx_padj = NA, CCS = NA,
        gate_class = "not-reproducible-at-step-0",
        note = "not raw-significant in our pseudobulk DE (LS vs H)")
      next
    }
    p1 <- m1[g]; p2 <- m2[g]
    ccs <- sum(c(!is.na(p1) && p1 < 0.05, !is.na(p2) && p2 < 0.05)) / 2
    gc <- if (ccs == 1) "robust" else if (ccs == 0.5) "tool-specific" else "erased"
    rows[[length(rows) + 1]] <- data.table(claimed_gene = g, our_celltype = ctname,
      raw_lfc = round(r$lfc, 3), raw_padj = signif(r$padj, 3), raw_significant = TRUE,
      decontx_padj = signif(p1, 3), soupx_padj = signif(p2, 3), CCS = ccs,
      gate_class = gc,
      note = paste0("lfc DecontX=", round(l1[g], 2), " SoupX=", round(l2[g], 2),
                    "; rho=", round(rho_used, 3)))
  }
}
out <- rbindlist(rows, fill = TRUE)
fwrite(out, file.path(tab, "TableS88_field_s08_gse220116_gate.csv"))
say("gate table:\n", paste(capture.output(print(out)), collapse = "\n"), sep = "")
say("DONE")
