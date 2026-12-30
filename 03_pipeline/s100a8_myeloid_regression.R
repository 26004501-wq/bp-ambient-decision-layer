# P1 (top-journal path A-2-1/B-12): within-data causal probe for fibroblast
# S100A8/S100A9. If raw fibroblast S100A8/S100A9 pseudobulk counts co-vary
# with each sample's myeloid content (and the co-variation disappears after
# DecontX correction), the "ambient/myeloid-derived RNA" reading gains
# within-data mechanistic support beyond the indirect HPA evidence.
#
# Design: 13 skin samples (5 BP, 8 HC). Per sample:
#   - fibroblast pseudobulk S100A8/S100A9 counts (raw + DecontX-corrected),
#     expressed as CPM within the fibroblast pseudobulk profile;
#   - myeloid fraction of the sample's skin cells:
#       main     = (Macrophage_DC + Neutrophil) / all skin cells
#       sens.    = + Mast + Basophil
#   - Spearman correlation across samples (exact p, n = 13).
# Output: TableS81_s100a8_myeloid_regression.csv (+ _per_sample companion).

suppressPackageStartupMessages({library(data.table); library(Matrix)})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab  <- file.path(root, "05_report/tables")
say <- function(...) cat("[s100reg]", format(Sys.time(), "%H:%M:%S"), ..., "\n")

mats <- readRDS(file.path(root, "04_results/full_cohort/qc2/pseudobulk_matrices.rds"))
pb <- mats$pb; pb_dec <- mats$pb_dec; rm(mats); gc(FALSE)
qm <- fread(file.path(tab, "TableS27_cell_metadata_qc_full.csv"))

skin <- qm[compartment == "skin" & group %in% c("BP", "HC")]
samples <- sort(unique(skin$sample_id))
say("skin samples:", length(samples))

## per-sample cell composition ------------------------------------------------
comp <- dcast(skin[, .(n = .N), by = .(sample_id, celltype)],
              sample_id ~ celltype, value.var = "n", fill = 0)
comp[, total := rowSums(.SD), .SDcols = -"sample_id"]
myel_types <- intersect(c("Macrophage_DC", "Neutrophil", "Mast", "Basophil"), names(comp))
comp[, myeloid_main := Macrophage_DC + Neutrophil]
comp[, myeloid_sens := myeloid_main + Mast + Basophil]
comp[, frac_main := myeloid_main / total]
comp[, frac_sens := myeloid_sens / total]
comp[, fib_n := Fibroblast]
grp <- unique(skin[, .(sample_id, group)])
comp <- grp[comp, on = "sample_id"]

## fibroblast pseudobulk gene CPM ---------------------------------------------
fib_keys <- paste(samples, "Fibroblast", sep = "|")
cpm <- function(m) {
  x <- as.matrix(m[fib_keys_c(fib_keys, m), , drop = FALSE])
  stopifnot(all(colnames(x) == fib_keys))  # safety: placeholder, replaced below
  x
}
fib_keys_c <- function(k, m) k  # identity helper (keys are columns)
extract <- function(m, gene) {
  v <- as.numeric(m[gene, fib_keys])
  lib <- as.numeric(Matrix::colSums(m[, fib_keys]))
  v / lib * 1e6
}
out_ps <- comp[, .(sample_id, group, frac_main, frac_sens, fib_n)]
for (gene in c("S100A8", "S100A9")) {
  out_ps[[paste0(gene, "_raw_cpm")]]  <- extract(pb, gene)
  out_ps[[paste0(gene, "_decont_cpm")]] <- extract(pb_dec, gene)
}
setorder(out_ps, group, sample_id)
fwrite(out_ps, file.path(tab, "TableS81b_s100a8_myeloid_per_sample.csv"))

## correlations ---------------------------------------------------------------
rows <- list()
for (gene in c("S100A8", "S100A9")) {
  for (assay in c("raw_cpm", "decont_cpm")) {
    for (md in c("main", "sens")) {
      x <- comp[[paste0("frac_", md)]]
      y <- out_ps[[paste0(gene, "_", assay)]]
      ct <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
      wt <- suppressWarnings(wilcox.test(y[comp$group == "BP"], y[comp$group == "HC"], exact = FALSE))
      rows[[length(rows) + 1]] <- data.frame(
        gene = gene, assay = assay, myeloid_definition = md, n = length(x),
        spearman_rho = unname(ct$estimate), p_value = ct$p.value,
        median_BP = median(y[comp$group == "BP"]), median_HC = median(y[comp$group == "HC"]),
        bp_vs_hc_wilcox_p = wt$p.value)
    }
  }
}
res <- rbindlist(rows)

## cross-compartment co-variation: fibroblast S100A8/A9 vs Macrophage_DC
## S100A8/A9 within the SAME sample (direct shared-source probe), plus the
## BP-vs-HC myeloid-content contrast
genv <- function(m, gene, ct) {
  k <- paste(samples, ct, sep = "|")
  v <- as.numeric(m[gene, k]); lib <- as.numeric(Matrix::colSums(m[, k]))
  v / lib * 1e6
}
for (gene in c("S100A8", "S100A9")) {
  ct2 <- suppressWarnings(cor.test(out_ps[[paste0(gene, "_raw_cpm")]],
                                   genv(pb, gene, "Macrophage_DC"),
                                   method = "spearman", exact = FALSE))
  rows[[length(rows) + 1]] <- data.frame(
    gene = gene, assay = "raw_cpm_vs_Macrophage_DC_same_sample",
    myeloid_definition = "cross-compartment", n = nrow(out_ps),
    spearman_rho = unname(ct2$estimate), p_value = ct2$p.value,
    median_BP = NA_real_, median_HC = NA_real_, bp_vs_hc_wilcox_p = NA_real_)
}
wt_f <- suppressWarnings(wilcox.test(frac_main ~ group, comp, exact = FALSE))
rows[[length(rows) + 1]] <- data.frame(
  gene = "myeloid_fraction", assay = "Macrophage_DC+Neutrophil_per_skin_sample",
  myeloid_definition = "group_contrast", n = nrow(comp),
  spearman_rho = NA_real_, p_value = NA_real_,
  median_BP = median(comp[group == "BP", frac_main]),
  median_HC = median(comp[group == "HC", frac_main]),
  bp_vs_hc_wilcox_p = wt_f$p.value)
res2 <- rbindlist(rows)
fwrite(res2, file.path(tab, "TableS81_s100a8_myeloid_regression.csv"))
say("results:"); print(res2)
