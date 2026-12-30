# Q1-aligned downstream-structure metrics (v14).
#
# Why: Janssen 2023 (Genome Biology), DecontX 2020 (Genome Biology) and the
# 2026 Nature Communications seven-tool benchmark all report clustering/
# structure readouts (average silhouette width, cluster purity, k-NN overlap)
# and cross-lineage marker specificity. Our v13 benchmark reported centroid
# label agreement and marker-rank stability but not these metrics.
#
# This script adds them on the identical 36,191-cell pilot matrix used for
# TableS67-S69, with three arms: raw, DecontX (DECON assay) and SoupX reduced
# mode (recomputed with the TableS67 protocol).
#
# Outputs:
#   TableS74_q1_structural_metrics.csv
#   TableS75_q1_marker_specificity.csv
#   q1_structural_runtime.csv (internal timing record)

suppressPackageStartupMessages({
  library(Seurat); library(SoupX); library(Matrix); library(data.table)
  library(cluster); library(RANN); library(irlba)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab <- file.path(root, "05_report/tables")
dir.create(tab, showWarnings = FALSE, recursive = TRUE)
say <- function(...) cat("[q1struct]", format(Sys.time(), "%H:%M:%S"), ..., "\n")
options(error = function() { traceback(3); quit(status = 1, save = "no") })
set.seed(42)

say("loading pilot object")
o <- readRDS(file.path(root, "04_results/public_pilot/results/seurat_final_qc2.rds"))
cnt <- Seurat::GetAssayData(o, "RNA", "counts")
dx  <- Seurat::GetAssayData(o, "DECON", "counts")
ct  <- as.character(o@meta.data[["celltype"]])
hvgs <- intersect(VariableFeatures(o), rownames(cnt))
stopifnot(identical(dim(cnt), dim(dx)), identical(rownames(cnt), rownames(dx)),
          length(ct) == ncol(cnt))
say("cells=", ncol(cnt), " genes=", nrow(cnt), " hvgs=", length(hvgs))

## ---- SoupX reduced mode (identical to downstream_integrity.R) ------------
t0 <- Sys.time()
sc <- SoupChannel(tod = cnt, toc = cnt, calcSoupProfile = FALSE)
tot <- Matrix::rowSums(cnt)
prof <- tot / sum(tot)
prof[is.na(prof)] <- 0
sc$soupProfile <- data.frame(est = prof, counts = as.numeric(tot))
sc <- setClusters(sc, ct)
sc <- autoEstCont(sc, tfidfMin = 1, soupQuantile = 0.9, doPlot = FALSE, verbose = FALSE)
# SoupX 1.6.2 stores the global estimate in fit$rhoEst (not $rho).
rho_raw <- sc$fit$rhoEst
rho <- suppressWarnings(as.numeric(unlist(rho_raw))[1])
if (!is.finite(rho)) rho <- 0.01
say("rho raw class=", paste(class(rho_raw), collapse = "/"),
    " length=", length(unlist(rho_raw)))
sx <- adjustCounts(sc, method = "subtraction", roundToInt = TRUE, verbose = 0)
if (is.null(colnames(sx))) colnames(sx) <- colnames(cnt)
if (is.null(rownames(sx))) rownames(sx) <- rownames(cnt)
rm(sc); gc(FALSE)
soup_runtime <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
say("SoupX rho=", round(rho, 4), " runtime=", round(soup_runtime, 1), "s")

## ---- stratified subsample for distance-based metrics ---------------------
TARGET <- 5000L
tabct <- table(ct)
prop <- tabct / length(ct)
per_type <- pmin(as.integer(tabct), pmax(20L, as.integer(round(TARGET * prop))))
names(per_type) <- names(tabct)
idx <- unlist(lapply(names(per_type), function(z) {
  x <- which(ct == z)
  sample(x, per_type[[z]])
}), use.names = FALSE)
set.seed(42)
sub_ct <- ct[idx]
say("structure subsample cells=", length(idx), " types=", length(unique(sub_ct)))

lognorm <- function(m) {
  cs <- Matrix::colSums(m)
  z <- m %*% Matrix::Diagonal(x = as.numeric(1 / pmax(cs, 1)))
  log1p(z * 1e4)
}
pcs_for <- function(m) {
  z <- lognorm(m[hvgs, idx, drop = FALSE])
  z <- as.matrix(t(z))                       # cells x genes
  z <- scale(z, center = TRUE, scale = TRUE)
  z[is.na(z)] <- 0
  p <- irlba::prcomp_irlba(z, n = 30L, center = FALSE, scale. = FALSE)
  p$x[, 1:30, drop = FALSE]
}

arm_mats <- list(raw = cnt, DecontX = dx, SoupX = sx)
pcs <- lapply(arm_mats, pcs_for)
ref_nn <- RANN::nn2(pcs$raw, k = 31L)$nn.idx[, -1, drop = FALSE]  # drop self

rows <- list()
for (nm in names(arm_mats)) {
  t1 <- Sys.time()
  d <- dist(pcs[[nm]])
  sil <- cluster::silhouette(as.integer(factor(sub_ct)), d)
  avg_sil <- mean(sil[, 3])
  per_class_sil <- tapply(sil[, 3], sub_ct, mean)

  nn <- RANN::nn2(pcs[[nm]], k = 31L)$nn.idx[, -1, drop = FALSE]
  ov <- mean(vapply(seq_len(nrow(nn)), function(i)
    length(intersect(nn[i, ], ref_nn[i, ])) / 30, numeric(1)))
  nb_lab <- matrix(sub_ct[nn], nrow = nrow(nn), ncol = ncol(nn))
  purity <- mean(vapply(seq_len(nrow(nb_lab)), function(i) {
    tb <- table(nb_lab[i, ])
    names(which.max(tb)) == sub_ct[i]
  }, logical(1)))

  rows[[nm]] <- data.frame(
    arm = nm, n_cells = length(idx), n_types = length(unique(sub_ct)),
    metric = c("average_silhouette_width", "neighbour_purity",
               "knn30_overlap_with_raw", "SoupX_rho_if_applicable"),
    value = c(avg_sil, purity, ov, if (nm == "SoupX") rho else NA_real_),
    stringsAsFactors = FALSE)
  for (z in names(per_class_sil)) {
    rows[[paste0(nm, "_", z)]] <- data.frame(
      arm = nm, n_cells = sum(sub_ct == z), n_types = 1L,
      metric = paste0("silhouette_", z), value = per_class_sil[[z]],
      stringsAsFactors = FALSE)
  }
  say(nm, ": silhouette=", round(avg_sil, 4), " purity=", round(purity, 4),
      " kNN overlap=", round(ov, 4), " elapsed=",
      round(as.numeric(difftime(Sys.time(), t1, units = "secs")), 1), "s")
}
fwrite(do.call(rbind, rows), file.path(tab, "TableS74_q1_structural_metrics.csv"))

## ---- cross-lineage marker specificity -----------------------------------
panels <- list(
  keratin   = c("KRT1","KRT5","KRT10","KRT14","KRT6A","KRT16"),
  immune    = c("PTPRC","CD3D","LYZ"),
  fibroblast= c("COL1A1","COL1A2","DPT","PDGFRA"),
  endothelial=c("PECAM1","VWF","CDH5"))
targets <- list(
  keratin = c("Keratinocyte1"),
  immune = c("CD4_T1","CD8_T1","Macrophage_DC1","NK1","B_cell1","Plasma_cell1","Mast1","Basophil1"),
  fibroblast = c("Fibroblast1"),
  endothelial = c("Endothelial1"))
mrows <- list()
for (p in names(panels)) {
  gg <- intersect(panels[[p]], rownames(cnt))
  if (!length(gg)) next
  off <- which(!(ct %in% targets[[p]]))
  for (nm in names(arm_mats)) {
    m <- arm_mats[[nm]]
    pos <- Matrix::colSums(m[gg, off, drop = FALSE]) > 0
    cnts <- as.numeric(Matrix::colSums(m[gg, off, drop = FALSE]))
    mrows[[length(mrows)+1]] <- data.frame(
      panel = p, genes = paste(gg, collapse = ";"), arm = nm,
      off_target_cells = length(off),
      off_target_positive_fraction = mean(pos),
      off_target_mean_counts = mean(cnts),
      stringsAsFactors = FALSE)
  }
}
ms <- do.call(rbind, mrows)
fwrite(ms, file.path(tab, "TableS75_q1_marker_specificity.csv"))
for (p in unique(ms$panel)) {
  z <- ms[ms$panel == p, ]
  say(p, " off-target positivity raw/DecontX/SoupX: ",
      paste(round(z$off_target_positive_fraction[z$arm %in% names(arm_mats)], 4), collapse = " / "))
}

write.csv(data.frame(step = c("SoupX_reduced_mode"), seconds = soup_runtime),
          file.path(root, "04_results/q1_structural_runtime.csv"), row.names = FALSE)
say("DONE")
