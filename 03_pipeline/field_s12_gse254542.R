# P2-9 S12: field reanalysis of Kersh 2024 lichen planus (GSE254542) -- FULL
# corrector gate on the original publication's claims (PMID 39190494):
#   "Basal keratinocytes and fibroblasts secrete CXCL9 and CXCL10, and
#    fibroblasts secrete CCL19."
# Gate genes: CXCL9, CXCL10, CCL19 (fibroblast + keratinocyte).
#
# Data: 20 per-sample filtered_feature_bc_matrix.zip (RAW integer counts).
# Groups: LP{1,3,4,5,6,9,11}L = affected skin (7), LP{...}NL = unaffected skin
# (7, within-patient), 6 PBMC (kept for DecontX background realism, excluded
# from DE).
#
# Pipeline (protocol-consistent):
#   QC 200-8,000 genes / >=500 UMI / <=20% mito; cap 3,000/library (seed 42)
#   coarse annotation (ker/fib/immune/endo argmax on log1p counts)
#   DecontX (z=celltype, maxIter=300, seed 42) + reduced-mode SoupX (autoEstCont)
#   pseudobulk DESeq2 ~group (L vs NL) on fibroblasts + keratinocytes
#   raw-only gate: raw-sig -> retained per corrector -> CCS (2 arms)
#
# Output: TableS87_field_s12_gse254542_gate.csv (+ contamination companions)

suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(SoupX); library(decontX)
  library(DESeq2); library(data.table)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
dir  <- file.path(root, "02_public_data/field_reanalysis/gse254542")
tab  <- file.path(root, "05_report/tables")
say <- function(...) cat("[s12]", format(Sys.time(), "%H:%M:%S"), ..., "\n")
options(error = function() { traceback(3); quit(status = 1, save = "no") })
set.seed(42)

## ---- unzip each sample zip into its own folder ------------------------------
zips <- list.files(dir, pattern = "_filtered_feature_bc_matrix.zip$", full.names = TRUE)
say("zips:", length(zips))
for (z in zips) {
  d <- file.path(dir, tools::file_path_sans_ext(basename(z)))
  if (!dir.exists(d)) { dir.create(d); unzip(z, exdir = d) }
}

## ---- read 10x per sample ----------------------------------------------------
read10x_dir <- function(d) {
  files <- list.files(d, recursive = TRUE, full.names = TRUE)
  bx <- files[grepl("barcodes", files)][1]
  ft <- files[grepl("features|genes", files)][1]
  mx <- files[grepl("matrix.mtx", files)][1]
  stopifnot(!is.na(bx), !is.na(ft), !is.na(mx))
  m <- Matrix::readMM(mx)
  feat <- fread(ft, header = FALSE)
  bxn <- fread(bx, header = FALSE)
  if (ncol(m) == nrow(bxn) && nrow(m) == nrow(feat)) {
    # genes x cells (standard Cell Ranger v3 layout)
  } else if (nrow(m) == nrow(bxn)) {
    m <- Matrix::t(m)
  }
  rownames(m) <- as.character(feat[[2]])
  colnames(m) <- as.character(bxn[[1]])
  m
}

mats <- list()
for (z in zips) {
  sid <- sub("_filtered_feature_bc_matrix$", "",
             tools::file_path_sans_ext(basename(z)))
  sid <- sub("^GSM\\d+_", "", sid)               # e.g. LP1L, LP1NL, LP1
  d <- file.path(dir, basename(z))
  d <- sub("\\.zip$", "", d)
  m <- read10x_dir(d)
  colnames(m) <- paste0(sid, "_", colnames(m))
  m <- m[!duplicated(rownames(m)), ]
  mats[[sid]] <- m
  say("  ", sid, ": ", nrow(m), " genes x ", ncol(m), " cells", sep = "")
}
is_skin <- !grepl("PBMC$", names(mats)) & grepl("L$|NL$", names(mats))
skin_ids <- names(mats)[grepl("L$", names(mats)) | grepl("NL$", names(mats))]
say("skin samples:", length(skin_ids))

all_genes <- sort(unique(unlist(lapply(mats, rownames))))
say("union genes:", length(all_genes))
cnt <- do.call(cbind, lapply(mats, function(m) {
  miss <- setdiff(all_genes, rownames(m))
  if (length(miss)) m <- rbind(m, Matrix::sparseMatrix(i = 1, j = 1, x = 0,
      dims = c(length(miss), ncol(m)), dimnames = list(miss, colnames(m))))
  m[all_genes, ]
}))
sid <- sub("_.*$", "", colnames(cnt))
grp <- ifelse(grepl("L$", sid) & !grepl("NL$", sid), "affected",
       ifelse(grepl("NL$", sid), "unaffected", "PBMC"))
say("total cells:", ncol(cnt), "| affected:", sum(grp == "affected"),
    " unaffected:", sum(grp == "unaffected"), " PBMC:", sum(grp == "PBMC"))

## ---- QC ---------------------------------------------------------------------
mt <- grepl("^MT-", all_genes)
umi <- as.numeric(Matrix::colSums(cnt))
nfeat <- as.numeric(Matrix::colSums(cnt > 0))
mito <- as.numeric(Matrix::colSums(cnt[mt, , drop = FALSE])) / pmax(umi, 1)
keep <- nfeat >= 200 & nfeat <= 8000 & umi >= 500 & mito <= 0.20
say("QC pass:", sum(keep), "/", ncol(cnt))
cnt <- cnt[, keep, drop = FALSE]
sid <- sid[keep]; grp <- grp[keep]
## cap 3,000/library
set.seed(42)
keep2 <- unlist(lapply(split(seq_len(ncol(cnt)), sid),
                       function(x) if (length(x) > 3000) sample(x, 3000) else x))
cnt <- cnt[, keep2, drop = FALSE]
sid <- sid[keep2]; grp <- grp[keep2]
say("after cap:", ncol(cnt), " cells")

## ---- coarse annotation ------------------------------------------------------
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

## ---- DecontX ----------------------------------------------------------------
say("DecontX on ", ncol(cnt), " cells (maxIter=300)")
z <- decontX::decontX(x = cnt, z = ct, maxIter = 300L, verbose = FALSE)
cor_dx <- z$decontXcounts
cor_dx@x <- round(cor_dx@x); dimnames(cor_dx) <- dimnames(cnt)
cont <- as.numeric(z$contamination)
dc <- data.table(sample_id = sid, celltype = ct, group = grp, contamination = cont)
fwrite(dc, file.path(tab, "TableS87_field_s12_decontx_per_cell.csv"))
sum_ct <- dc[celltype %in% c("Fibroblast", "Keratinocyte"),
             .(mean_contamination = mean(contamination), n = .N),
             by = .(celltype, group)]
fwrite(sum_ct, file.path(tab, "TableS87_field_s12_contamination.csv"))
say("contamination by type/group:\n",
    paste(capture.output(print(sum_ct)), collapse = "\n"), sep = "")

## ---- reduced-mode SoupX -----------------------------------------------------
say("SoupX reduced mode")
sc <- SoupChannel(tod = cnt, toc = cnt, calcSoupProfile = FALSE)
tot <- Matrix::rowSums(cnt); prof <- tot / sum(tot); prof[is.na(prof)] <- 0
sc$soupProfile <- data.frame(est = prof, counts = as.numeric(tot))
sc <- setClusters(sc, ct)
rho_used <- NA_real_
sc <- tryCatch({
  sc2 <- autoEstCont(sc, tfidfMin = 1, soupQuantile = 0.9, doPlot = FALSE, verbose = FALSE)
  rho_used <- suppressWarnings(as.numeric(unlist(sc2$fit$rhoEst))[1])
  sc2
}, error = function(e) {
  say("  autoEstCont failed (", conditionMessage(e), ") -> fixed rho=0.05", sep = "")
  rho_used <<- 0.05
  setCont(sc, 0.05)
})
cor_sx <- adjustCounts(sc, method = "subtraction", roundToInt = TRUE, verbose = 0)
dimnames(cor_sx) <- dimnames(cnt)
say("SoupX done; rho=", round(rho_used, 4), sep = "")

## ---- pseudobulk DESeq2, L vs NL (skin only) ---------------------------------
de_one <- function(m, ctname) {
  idx <- which(ct == ctname & grp %in% c("affected", "unaffected"))
  if (length(idx) < 8) return(NULL)
  key <- paste0(sid[idx], "_", grp[idx])
  keys <- sort(unique(key))
  B <- Matrix::sparseMatrix(i = seq_along(key), j = match(key, keys),
                            x = 1, dims = c(length(key), length(keys)))
  mm <- as.matrix(m[, idx, drop = FALSE] %*% B)
  colnames(mm) <- keys
  mm <- mm[Matrix::rowSums(mm) >= 10, , drop = FALSE]
  ng <- sub("_(affected|unaffected)$", "", colnames(mm))
  ng <- sub("L$", "", ng); ng <- sub("NL$", "", ng)
  dd <- data.frame(group = factor(ifelse(grepl("_affected$", colnames(mm)), "affected", "unaffected"),
                                 levels = c("unaffected", "affected")))
  dds <- DESeqDataSetFromMatrix(round(mm), dd, design = ~ group)
  dds <- suppressWarnings(suppressMessages(DESeq(dds, quiet = TRUE)))
  rr <- suppressMessages(results(dds, contrast = c("group", "affected", "unaffected")))
  data.frame(gene = rownames(rr), lfc = as.numeric(rr$log2FoldChange),
             padj = as.numeric(rr$padj))
}
gate_genes <- c("CXCL9", "CXCL10", "CCL19")
rows <- list()
for (ctname in c("Fibroblast", "Keratinocyte")) {
  a <- de_one(cnt, ctname); b1 <- de_one(cor_dx, ctname); b2 <- de_one(cor_sx, ctname)
  if (is.null(a) || is.null(b1) || is.null(b2)) { say("  ", ctname, ": insufficient cells"); next }
  sig <- a[!is.na(a$padj) & a$padj < 0.05, ]
  say("  ", ctname, ": raw-sig=", nrow(sig), sep = "")
  m1 <- setNames(b1$padj, b1$gene); m2 <- setNames(b2$padj, b2$gene)
  l1 <- setNames(b1$lfc, b1$gene); l2 <- setNames(b2$lfc, b2$gene)
  for (g in gate_genes) {
    r <- sig[sig$gene == g, ]
    if (!nrow(r)) {
      rows[[length(rows) + 1]] <- data.table(claimed_gene = g, our_celltype = ctname,
        raw_lfc = NA, raw_padj = NA, raw_significant = FALSE,
        decontx_padj = NA, soupx_padj = NA, CCS = NA,
        gate_class = "not-reproducible-at-step-0",
        note = "not raw-significant in our pseudobulk DE (L vs NL)")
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
fwrite(out, file.path(tab, "TableS87_field_s12_gse254542_gate.csv"))
say("gate table:\n", paste(capture.output(print(out)), collapse = "\n"), sep = "")
say("DONE")
