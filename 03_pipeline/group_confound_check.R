# P1 (top-journal path B-9): group-vs-technical confounding check.
#
# Question: do BP and HC skin libraries differ in sequencing depth or
# composition, which would confound the group-level DE effect sizes that
# feed the raw-significant gene sets? The stability benchmark itself is
# internally valid (raw and corrected arms share identical libraries, so
# depth affects both arms identically), but the specific genes entering
# the CCS carry the confounding and it must be disclosed.
#
# Outputs: TableS82_group_depth_composition.csv (per cell type, per library)

suppressPackageStartupMessages({library(data.table); library(Matrix)})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab  <- file.path(root, "05_report/tables")

mats <- readRDS(file.path(root, "04_results/full_cohort/qc2/pseudobulk_matrices.rds"))
pb <- mats$pb; rm(mats); gc(FALSE)
qm <- fread(file.path(tab, "TableS27_cell_metadata_qc_full.csv"))
skin <- qm[compartment == "skin" & group %in% c("BP", "HC")]
samples <- sort(unique(skin$sample_id))
cnt <- skin[, .(n = .N), by = .(sample_id, celltype, group)]

res <- list(); comp <- list()
for (ct in c("Keratinocyte", "Fibroblast", "Endothelial", "Mast")) {
  cn <- cnt[celltype == ct][match(samples, sample_id)]
  ctot <- as.numeric(Matrix::colSums(pb[, paste(samples, ct, sep = "|")]))
  cn[, total_umi := ctot][, umi_per_cell := total_umi / n]
  wt <- suppressWarnings(wilcox.test(umi_per_cell ~ group, cn, exact = FALSE))
  res[[ct]] <- data.frame(celltype = ct,
    median_BP = median(cn[group == "BP"]$umi_per_cell),
    median_HC = median(cn[group == "HC"]$umi_per_cell),
    BP_HC_ratio = median(cn[group == "BP"]$umi_per_cell) / median(cn[group == "HC"]$umi_per_cell),
    wilcox_p = wt$p.value)
  comp[[ct]] <- cn[, .(sample_id, group, celltype, n_cells = n, umi_per_cell = round(umi_per_cell))]
}
summ <- rbindlist(res)
perlib <- rbindlist(comp)
# library composition (fibroblast fraction)
sw <- dcast(cnt, sample_id + group ~ celltype, value.var = "n", fill = 0)
cts <- setdiff(names(sw), c("sample_id", "group"))
sw[, total := rowSums(.SD), .SDcols = cts]
sw[, fib_fraction := round(Fibroblast / total, 4)]
out <- merge(perlib, sw[, .(sample_id, fib_fraction)], by = "sample_id", all.x = TRUE)
fwrite(out, file.path(tab, "TableS82_group_depth_composition.csv"))
fwrite(summ, file.path(tab, "TableS82_group_depth_composition_summary.csv"))
cat("== depth summary ==\n"); print(summ)
cat("\n== fibroblast fraction per library ==\n")
print(sw[order(group, sample_id), .(sample_id, group, Fibroblast, total, fib_fraction)])
