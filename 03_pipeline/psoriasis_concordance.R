# P1-1 finisher: TableS42 (psoriasis contamination ranking) already exists from
# the interrupted run; only the BP-vs-psoriasis rank concordance was missing.
# Recomputes TableS43 from existing tables in seconds. No re-annotation, no re-run.
suppressPackageStartupMessages({library(data.table)})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab <- file.path(root, "05_report/tables")

pso <- fread(file.path(tab, "TableS42_psoriasis_contamination.csv"))
bp  <- fread(file.path(tab, "TableS16_decontx_by_celltype.csv"))

# BP side: skin compartments only, n-weighted mean contamination per cell type
bp_cols <- intersect(c("comp_group", "celltype", "mean_contamination", "n_cells"), names(bp))
if (!"comp_group" %in% names(bp)) bp[, comp_group := NA_character_]
bp_skin <- bp[is.na(comp_group) | grepl("skin", comp_group, fixed = TRUE), ]
bp_agg <- bp_skin[, .(mean_contamination = weighted.mean(mean_contamination, n_cells)),
                  by = celltype]

# coarse psoriasis labels -> nearest BP cell-type labels
map <- c(keratinocyte = "Keratinocyte1", fibroblast = "Fibroblast1",
         immune = "Macrophage_DC1", endothelial = "Endothelial1")
common <- intersect(names(map), pso$coarse_type)
x <- bp_agg[match(map[common], bp_agg$celltype), ]$mean_contamination
y <- pso$mean_contamination[match(common, pso$coarse_type)]
rho <- suppressWarnings(cor(x, y, method = "spearman"))

fwrite(data.frame(metric = c("n_celltypes_compared", "spearman_rho", "interpretation"),
                  value = c(length(common), round(rho, 3),
                            "transferability audit only; not BP validation")),
       file.path(tab, "TableS43_psoriasis_rank_concordance.csv"))
cat("[psoriasis-fin] rho =", round(rho, 3), "over", length(common),
    "cell types:", paste(common, collapse = ", "), "\n")
cat("[psoriasis-fin] DONE\n")
