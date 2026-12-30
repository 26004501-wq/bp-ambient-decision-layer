# P0-extension: UCell signature-scoring sensitivity check.
# Re-scores the keratin-contamination panel and two biology signatures with
# UCell (rank-based, depth-robust) on the pilot object and compares group
# effects with the previously used AddModuleScore-style panel positivity.
# Output: TableS57_ucell_sensitivity.csv
suppressPackageStartupMessages({
  library(Seurat); library(UCell); library(data.table)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab <- file.path(root, "05_report/tables")
say <- function(..., sep = " ") cat("[ucell]", format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = sep)

say("loading pilot object")
o <- readRDS(file.path(root, "04_results/public_pilot/results/seurat_final_qc2.rds"))
say("cells=", ncol(o), sep = "")

sigs <- list(
  keratin_panel = c("KRT1", "KRT5", "KRT10", "KRT14", "KRT6A", "KRT16"),
  type2_matrix = c("CCL26", "CCL13", "TNC", "POSTN", "COL12A1"),
  interferon = c("IFI27", "IFI44", "ISG15", "MX1", "OAS1"))

say("AddModuleScore_UCell")
o <- AddModuleScore_UCell(o, features = sigs, name = "_UCell")

md <- as.data.frame(o@meta.data)
md <- md[md$compartment == "skin" & md$group %in% c("BP", "HC"), , drop = FALSE]

rows <- list()
for (sg in names(sigs)) {
  col <- paste0(sg, "_UCell")
  md$v <- md[[col]]
  # group effect: mean difference + rank-based Mann-Whitney
  bp <- md$v[md$group == "BP"]; hc <- md$v[md$group == "HC"]
  mw <- suppressWarnings(wilcox.test(bp, hc))
  rows[[length(rows) + 1]] <- data.frame(
    signature = sg, score_method = "UCell",
    mean_BP = round(mean(bp), 4), mean_HC = round(mean(hc), 4),
    mean_difference = round(mean(bp) - mean(hc), 4),
    mannwhitney_p = signif(mw$p.value, 3), n_cells = length(md$v))
  # per cell type mean (fibroblasts vs keratinocytes) to mirror the panel analysis
  for (ctv in c("Fibroblast1", "Keratinocyte1")) {
    sub <- md[md$celltype == ctv, ]
    rows[[length(rows) + 1]] <- data.frame(
      signature = paste0(sg, "_", ctv), score_method = "UCell",
      mean_BP = round(mean(sub$v[sub$group == "BP"]), 4),
      mean_HC = round(mean(sub$v[sub$group == "HC"]), 4),
      mean_difference = round(mean(sub$v[sub$group == "BP"]) - mean(sub$v[sub$group == "HC"]), 4),
      mannwhitney_p = NA_real_, n_cells = nrow(sub))
  }
}
out <- do.call(rbind, rows)
fwrite(out, file.path(tab, "TableS57_ucell_sensitivity.csv"))
say("results:\n", paste(capture.output(print(out)), collapse = "\n"), sep = "")
say("DONE")
