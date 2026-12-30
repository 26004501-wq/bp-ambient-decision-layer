# P2-9 S13: field reanalysis of Zheng 2022 SCLE (GSE210939) -- category gates.
#
# Claims (PMID 36343898, abstract):
#   "In SCLE, stromal cells, such as keratinocytes and fibroblasts, showed
#    enhanced chemotactic functions for recruiting immune cells."  -> chemokine
#   "interferon-related genes were identified as key intermediate genes in the
#    potential trajectory of fibroblasts, keratinocytes, and B cells from HCs
#    to SCLE." -> ISG category (B cells outside coarse scope)
#
# Design decision (documented in TableS84): the deposit contains only 3 SCLE
# lesion count matrices; healthy controls are integrated from GSE162183
# (Ctrl1-3 healthy skin, the same raw-count matrix already used for the PSO
# audit) processed with the identical pipeline. Cross-study integration is a
# disclosed limitation (protocol clause 4); no direct same-study control
# exists.
#
# Pipeline: QC (200-8,000 genes, >=500 UMI, <=20% mito, cap 3,000/library,
# seed 42) -> coarse annotation -> DecontX (z=ct, maxIter=300) + SoupX
# (reduced) -> pseudobulk DESeq2 SCLE vs HC -> category gates (mean CCS of
# ISG and chemokine panels among raw-significant genes, fibroblast +
# keratinocyte).
#
# Output: TableS89_field_s13_gse210939_gate.csv (+ contamination companions)

suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(decontX); library(SoupX)
  library(DESeq2)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
dir  <- file.path(root, "02_public_data/field_reanalysis/gse210939")
tab  <- file.path(root, "05_report/tables")
say <- function(..., sep = " ") cat("[s13]", format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = sep)
options(error = function() { traceback(3); quit(status = 1, save = "no") })
set.seed(42)

## ---- SCLE lesion count matrices ---------------------------------------------
files <- list.files(dir, pattern = "^GSM6443\\d+_scle\\d+\\.matrix\\.csv\\.gz$", full.names = TRUE)
say("SCLE files:", length(files))
mats <- list()
for (f in files) {
  sid <- sub("^GSM6443\\d+_", "", sub("\\.matrix\\.csv\\.gz$", "", basename(f)))  # scle1/2/3
  d <- fread(f, nThread = 2)
  genes <- as.character(d[[1]])
  m <- as(as.matrix(d[, -1]), "dgCMatrix")
  rownames(m) <- genes
  colnames(m) <- paste0(sid, "_", colnames(m))
  mats[[sid]] <- m
  say("  ", sid, ": ", nrow(m), " genes x ", ncol(m), " cells", sep = "")
}

## ---- GSE162183 healthy arm (Ctrl1-3) ----------------------------------------
say("loading GSE162183 raw matrix (HC arm)")
dt <- fread(file.path(root, "02_public_data/GSE162183/GSE162183_Raw_gene_counts_matrix.tab.gz"),
            nThread = 4)
g2 <- as.character(dt[[1]])
c2 <- colnames(dt)[-1]
sel <- startsWith(c2, "Ctrl")
selpos <- which(sel) + 1L                     # +1: first column is gene symbol
m2 <- as.matrix(dt[, selpos, with = FALSE])
say("HC matrix class: ", paste(class(m2[, 1]), collapse = ","), "; dim=", nrow(m2), "x", ncol(m2), sep = "")
if (is.character(m2)) {
  bad <- which(sapply(seq_len(ncol(m2)), function(j) is.character(m2[, j])))
  say("character columns detected:", length(bad), "-> coercing to numeric")
  m2 <- apply(m2, 2, function(x) suppressWarnings(as.numeric(x)))
}
storage.mode(m2) <- "numeric"
m2 <- as(m2, "dgCMatrix")
rownames(m2) <- g2; colnames(m2) <- c2[sel]
rm(dt); gc(FALSE)
say("HC arm cells:", ncol(m2))
mats[["HC1"]] <- m2  # kept as one block; per-cell sample ids refined below

all_genes <- sort(unique(unlist(lapply(mats, rownames))))
say("union genes:", length(all_genes))
cnt <- do.call(cbind, lapply(mats, function(m) {
  miss <- setdiff(all_genes, rownames(m))
  if (length(miss)) m <- rbind(m, Matrix::sparseMatrix(i = 1, j = 1, x = 0,
      dims = c(length(miss), ncol(m)), dimnames = list(miss, colnames(m))))
  m[all_genes, ]
}))
rm(mats, m2); gc(FALSE)
sid <- sub("_.*$", "", colnames(cnt))                # scle1/2/3 or HC1
sid[sid == "HC1"] <- paste0("HC", sub("_.*$", "", sub("^HC1_", "", colnames(cnt)[sid == "HC1"])))
grp <- ifelse(startsWith(sid, "scle"), "SCLE", "HC")
say("cells:", ncol(cnt), "| SCLE:", sum(grp == "SCLE"), " HC:", sum(grp == "HC"))

## ---- QC ---------------------------------------------------------------------
mt <- grepl("^MT-", all_genes)
umi <- as.numeric(Matrix::colSums(cnt))
nfeat <- as.numeric(Matrix::colSums(cnt > 0))
mito <- as.numeric(Matrix::colSums(cnt[mt, , drop = FALSE])) / pmax(umi, 1)
keep <- nfeat >= 200 & nfeat <= 8000 & umi >= 500 & mito <= 0.20
say("QC pass:", sum(keep), "/", ncol(cnt))
cnt <- cnt[, keep, drop = FALSE]; sid <- sid[keep]; grp <- grp[keep]
set.seed(42)
keep2 <- unlist(lapply(split(seq_len(ncol(cnt)), sid),
                       function(x) if (length(x) > 3000) sample(x, 3000) else x))
cnt <- cnt[, keep2, drop = FALSE]; sid <- sid[keep2]; grp <- grp[keep2]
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
dc <- data.table(sample_id = sid, celltype = ct, group = grp,
                 contamination = as.numeric(z$contamination))
sum_ct <- dc[celltype %in% c("Fibroblast", "Keratinocyte"),
             .(mean_contamination = mean(contamination), n = .N), by = .(celltype, group)]
fwrite(dc, file.path(tab, "TableS89_field_s13_decontx_per_cell.csv"))
fwrite(sum_ct, file.path(tab, "TableS89_field_s13_contamination.csv"))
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

## ---- pseudobulk DESeq2 (SCLE vs HC) ------------------------------------------
de_one <- function(m, ctname) {
  idx <- which(ct == ctname)
  if (length(idx) < 8) return(NULL)
  key <- paste0(sid[idx], "_", grp[idx])
  keys <- sort(unique(key))
  B <- Matrix::sparseMatrix(i = seq_along(key), j = match(key, keys),
                            x = 1, dims = c(length(key), length(keys)))
  mm <- as.matrix(m[, idx, drop = FALSE] %*% B)
  colnames(mm) <- keys
  mm <- mm[Matrix::rowSums(mm) >= 10, , drop = FALSE]
  dd <- data.frame(group = factor(ifelse(grepl("_SCLE$", colnames(mm)), "SCLE", "HC"),
                                 levels = c("HC", "SCLE")))
  dds <- DESeqDataSetFromMatrix(round(mm), dd, design = ~ group)
  dds <- suppressWarnings(suppressMessages(DESeq(dds, quiet = TRUE)))
  rr <- suppressMessages(results(dds, contrast = c("group", "SCLE", "HC")))
  data.frame(gene = rownames(rr), lfc = as.numeric(rr$log2FoldChange),
             padj = as.numeric(rr$padj))
}
ISG <- c("IFI27","IFI44L","IFI6","IFIT1","IFIT2","IFIT3","IFITM3","ISG15","ISG20",
         "MX1","MX2","OAS1","OAS2","OAS3","OASL","RSAD2","IRF7","STAT1")
CHEMO <- c("CCL2","CCL13","CCL17","CCL18","CCL19","CCL20","CXCL8","CXCL9","CXCL10",
           "CXCL11","CXCL12","IL6","IL11","IL26","LIF","CSF2","CSF3","PLA2G2A")
rows <- list()
for (ctname in c("Fibroblast", "Keratinocyte")) {
  a <- de_one(cnt, ctname); b1 <- de_one(cor_dx, ctname); b2 <- de_one(cor_sx, ctname)
  if (is.null(a) || is.null(b1) || is.null(b2)) { say("  ", ctname, ": skipped"); next }
  sig <- a[!is.na(a$padj) & a$padj < 0.05, ]
  say("  ", ctname, ": raw-sig=", nrow(sig), sep = "")
  m1 <- setNames(b1$padj, b1$gene); m2 <- setNames(b2$padj, b2$gene)
  for (cat_name in c("ISG", "chemokine")) {
    panel <- if (cat_name == "ISG") ISG else CHEMO
    sub <- sig[sig$gene %in% panel, ]
    if (!nrow(sub)) {
      rows[[length(rows) + 1]] <- data.table(category = cat_name, our_celltype = ctname,
        n_in_raw_sig = 0, mean_CCS = NA, n_robust = NA, n_toolspecific = NA, n_erased = NA,
        gate_class = "no-panel-genes-in-raw-sig", note = "")
      next
    }
    p1 <- m1[sub$gene]; p2 <- m2[sub$gene]
    ccs <- ifelse(!is.na(p1) & p1 < 0.05, 1, 0) * 0.5 + ifelse(!is.na(p2) & p2 < 0.05, 1, 0) * 0.5
    rows[[length(rows) + 1]] <- data.table(category = cat_name, our_celltype = ctname,
      n_in_raw_sig = nrow(sub), mean_CCS = round(mean(ccs), 3),
      n_robust = sum(ccs == 1), n_toolspecific = sum(ccs == 0.5), n_erased = sum(ccs == 0),
      gate_class = paste0("category-gate: mean CCS ", round(mean(ccs), 3)),
      note = paste0("panel genes in raw-sig: ", paste(sub$gene, collapse = ",")))
  }
}
out <- rbindlist(rows, fill = TRUE)
fwrite(out, file.path(tab, "TableS89_field_s13_gse210939_gate.csv"))
say("gate table:\n", paste(capture.output(print(out)), collapse = "\n"), sep = "")
say("DONE")
