# P2-9 S07 deepdive: per-library presence checks + myeloid-marker ambient probe.
#
# Reuses the EXACT main-gate pipeline (116 libraries, QC 200-8,000 genes /
# >=500 UMI / <=20% mito, cap 1,500/library, seed 42, same annotation markers,
# DecontX maxIter=300) so that annotations and contamination values match
# TableS93 exactly.
#
# Deepdive questions:
#   (A) Do the S07 claim genes (TNFRSF12A/APOD/LYZ/TNFSF12) show a
#       "expressed in most lesional libraries but not differential at coarse
#       pool" signature (subpopulation dilution), or are they broadly absent?
#       -> per-library expression + presence summary (TableS94/S95).
#   (B) Is the LYZ "keratinocyte/fibroblast" signal ambient tracking?
#       -> per-library myeloid fraction vs LYZ expression vs contamination
#       (TableS96), mirroring the S100A8 probe (TableS81).
#
# Outputs: TableS94/S95/S96 (+ cell-level target-gene cache rds)

suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(decontX)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
dirf <- file.path(root, "02_public_data/field_reanalysis")
d7   <- file.path(dirf, "gse328048")
tab  <- file.path(root, "05_report/tables")
res  <- file.path(root, "04_results")
say <- function(..., sep = " ") cat("[s07dd]", format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = sep)
options(error = function() { traceback(3); quit(status = 1, save = "no") })

smap <- fread(file.path(dirf, "gse328048_sample_map.csv")); setkey(smap, gsm)
say("sample map:", nrow(smap))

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

libs <- list.files(d7, pattern = "_filtered_matrix.mtx.gz$", full.names = TRUE)
say("libraries:", length(libs))
mats <- list(); grp_of <- list(); biop_of <- list()
CAP0 <- 1500L
set.seed(42)
for (mx in libs) {
  base <- sub("_filtered_matrix.mtx.gz$", "", basename(mx))
  gsm <- sub("^(GSM\\d+)_.*$", "\\1", base)
  key <- smap[gsm]$key; grp <- smap[gsm]$group
  bx <- file.path(d7, paste0(base, "_filtered_barcodes.tsv.gz"))
  ft <- file.path(d7, paste0(base, "_filtered_features.tsv.gz"))
  if (!file.exists(ft)) ft <- file.path(d7, paste0(base, "_filtered_genes.tsv.gz"))
  m <- read10x_pair(bx, ft, mx, base)
  mtg <- grepl("^MT-", rownames(m))
  umi_l <- as.numeric(Matrix::colSums(m))
  nf_l <- as.numeric(Matrix::colSums(m > 0))
  mi_l <- if (any(mtg)) as.numeric(Matrix::colSums(m[mtg, , drop = FALSE])) / pmax(umi_l, 1) else rep(0, ncol(m))
  kl <- which(nf_l >= 200 & nf_l <= 8000 & umi_l >= 500 & mi_l <= 0.20)
  m <- m[, kl, drop = FALSE]
  if (ncol(m) > CAP0) m <- m[, sample(seq_len(ncol(m)), CAP0), drop = FALSE]
  mats[[base]] <- m
  grp_of[[base]] <- grp
  biop_of[[base]] <- key
  say("  ", base, ": ", ncol(m), " cells kept (", grp, ")", sep = "")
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
grp_all <- unlist(grp_of); biop_all <- unlist(biop_of)
tags <- sub("_[^_]*$", "", colnames(cnt))
grp <- unname(grp_all[tags]); biop <- unname(biop_all[tags])
lib <- sub("_.*$", "", colnames(cnt))
stopifnot(!any(is.na(grp)), !any(is.na(biop)))
say("merged:", ncol(cnt), " cells")

## ---- annotation (identical to main gate) -------------------------------------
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

## ---- DecontX (identical params) -----------------------------------------------
say("DecontX on ", ncol(cnt), " cells (maxIter=300)")
z <- decontX::decontX(x = cnt, z = ct, maxIter = 300L, verbose = FALSE)
contam <- as.numeric(z$contamination)
say("DecontX done; mean contamination=", round(mean(contam), 4), sep = "")

## ---- deepdive A: per-library expression of claim genes ------------------------
TARGET <- c("APOD", "LYZ", "TNFSF12", "TNFRSF12A", "CCL19", "IL6", "KRT14", "COL1A1")
tg <- intersect(TARGET, all_genes)
g_raw <- lmat[tg, , drop = FALSE]          # genes x cells, raw log1p
cor_dx <- z$decontXcounts
cor_dx@x <- round(cor_dx@x); dimnames(cor_dx) <- dimnames(cnt)
g_dx <- cor_dx[tg, , drop = FALSE]; g_dx@x <- log1p(g_dx@x)

per_lib <- rbindlist(lapply(seq_along(tg), function(i) {
  g <- tg[i]
  data.table(gene = g, library = lib, biopsy = biop, group = grp, celltype = ct,
             raw_log1p = as.numeric(g_raw[i, ]),
             dx_log1p = as.numeric(g_dx[i, ]),
             contamination = contam)
}))
per_lib <- per_lib[, .(
    n_cells = .N,
    mean_raw_log1p = round(mean(raw_log1p), 3),
    frac_pos_raw = round(mean(raw_log1p > 0), 3),
    mean_dx_log1p = round(mean(dx_log1p), 3),
    mean_contamination = round(mean(contamination), 3)),
  by = .(gene, library, biopsy, group, celltype)]
fwrite(per_lib, file.path(tab, "TableS94_field_s07_per_library_expression.csv"))
say("TableS94 rows:", nrow(per_lib))

## presence summary: a library "expresses" a gene if mean raw log1p > 0.05
## and >=5% of that celltype's cells carry at least one transcript.
pres <- per_lib[, .(
    n_libs = .N,
    n_libs_expressing = sum(mean_raw_log1p > 0.05 & frac_pos_raw >= 0.05),
    median_mean_raw = round(median(mean_raw_log1p), 3),
    max_mean_raw = round(max(mean_raw_log1p), 3),
    median_mean_dx = round(median(mean_dx_log1p), 3)),
  by = .(gene, celltype, group)]
fwrite(pres, file.path(tab, "TableS95_field_s07_presence_summary.csv"))
say("presence:\n", paste(capture.output(print(pres)), collapse = "\n"), sep = "")

## ---- deepdive B: LYZ ambient probe --------------------------------------------
libsum <- data.table(library = lib, biopsy = biop, group = grp, celltype = ct,
                     contamination = contam, raw_log1p = as.numeric(g_raw["LYZ", ]))
probe <- libsum[, .(
    n_total = .N,
    immune_frac = round(mean(celltype == "Immune"), 3),
    fib_contam = round(mean(contamination[celltype == "Fibroblast"]), 3),
    ker_contam = round(mean(contamination[celltype == "Keratinocyte"]), 3),
    fib_lyz_fracpos = round(mean(raw_log1p[celltype == "Fibroblast"] > 0), 3),
    fib_lyz_mean = round(mean(raw_log1p[celltype == "Fibroblast"]), 3),
    ker_lyz_fracpos = round(mean(raw_log1p[celltype == "Keratinocyte"] > 0), 3),
    ker_lyz_mean = round(mean(raw_log1p[celltype == "Keratinocyte"]), 3),
    immune_lyz_mean = round(mean(raw_log1p[celltype == "Immune"]), 3)),
  by = .(library, biopsy, group)]
fwrite(probe, file.path(tab, "TableS96_field_s07_lyz_ambient_probe.csv"))

sp <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 5) return(c(NA, NA))
  tt <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman"))
  c(round(unname(tt$estimate), 3), signif(tt$p.value, 3))
}
r1 <- sp(probe$immune_frac, probe$fib_lyz_mean)
r2 <- sp(probe$fib_contam,  probe$fib_lyz_mean)
r3 <- sp(probe$ker_contam,  probe$ker_lyz_mean)
r4 <- sp(probe$immune_frac, probe$ker_lyz_mean)
say("Spearman immune_frac ~ fib_LYZ_mean: rho=", r1[1], " p=", r1[2], sep = "")
say("Spearman fib_contam    ~ fib_LYZ_mean: rho=", r2[1], " p=", r2[2], sep = "")
say("Spearman ker_contam    ~ ker_LYZ_mean: rho=", r3[1], " p=", r3[2], sep = "")
say("Spearman immune_frac   ~ ker_LYZ_mean: rho=", r4[1], " p=", r4[2], sep = "")
corr <- data.table(
  comparison = c("immune_fraction ~ fibroblast_LYZ_mean", "fibroblast_contamination ~ fibroblast_LYZ_mean",
                 "keratinocyte_contamination ~ keratinocyte_LYZ_mean", "immune_fraction ~ keratinocyte_LYZ_mean"),
  spearman_rho = c(r1[1], r2[1], r3[1], r4[1]), p_value = c(r1[2], r2[2], r3[2], r4[2]),
  n_libraries = nrow(probe))
fwrite(corr, file.path(tab, "TableS96b_field_s07_lyz_probe_correlations.csv"))

## ---- cell-level cache for follow-ups -------------------------------------------
saveRDS(list(metadata = data.table(library = lib, biopsy = biop, group = grp, celltype = ct,
                                    contamination = contam),
             target_raw_log1p = as.matrix(g_raw),
             target_dx_log1p = as.matrix(g_dx)),
        file.path(res, "field_s07_deepdive_cache.rds"))
say("cache saved; DONE")
