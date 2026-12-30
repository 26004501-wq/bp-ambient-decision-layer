# P2-1: DoubletFinder vs scDblFinder consensus on the pilot subset (13 samples).
# Uses fixed pN=0.25, pK=0.01 (standard recommendation) to avoid the Windows-
# incompatible parallel paramSweep. Sensitivity analysis only.
suppressPackageStartupMessages({
  library(Seurat); library(DoubletFinder); library(data.table)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab <- file.path(root, "05_report/tables")
say <- function(..., sep = " ") cat("[dbl2]", format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = sep)
set.seed(42)

o <- readRDS(file.path(root, "04_results/public_pilot/results/seurat_final_qc2.rds"))
say("cells=", ncol(o), sep = "")
if (is.null(o$is_doublet)) stop("scDblFinder labels missing")
o <- SetIdent(o, value = "seurat_clusters")
# Ensure PCA is present and compatible
if (is.null(o@reductions$pca)) stop("PCA missing")
n_pcs <- min(20, ncol(o@reductions$pca@cell.embeddings))
n_exp <- round(0.06 * ncol(o))
say("running doubletFinder pN=0.25 pK=0.01 nExp=", n_exp, sep = "")
o <- doubletFinder(o, PCs = 1:n_pcs, pN = 0.25, pK = 0.01, nExp = n_exp)
df_col <- grep("^DF.classifications", names(o@meta.data), value = TRUE)
if (!length(df_col)) stop("DoubletFinder classification column not found")
df_call <- as.character(o@meta.data[[df_col[1]]]) == "Doublet"

cmp <- data.frame(cell = colnames(o),
                  scDblFinder = as.logical(o$is_doublet),
                  DoubletFinder = as.logical(df_call),
                  comp_group = paste0(o$group, "-", o$compartment))
fwrite(cmp, file.path(tab, "TableS44_doublet_detector_agreement.csv"))
agree <- mean(cmp$scDblFinder == cmp$DoubletFinder)
both <- sum(cmp$scDblFinder & cmp$DoubletFinder)
union_n <- sum(cmp$scDblFinder | cmp$DoubletFinder)
summ <- data.frame(metric = c("n_cells", "scDblFinder_called", "DoubletFinder_called",
                              "both_called", "agreement_fraction", "jaccard",
                              "pN", "pK", "nExp"),
                   value = c(nrow(cmp), sum(cmp$scDblFinder), sum(cmp$DoubletFinder),
                             both, agree, if (union_n) both / union_n else 0,
                             0.25, 0.01, n_exp))
fwrite(summ, file.path(tab, "TableS45_doublet_detector_summary.csv"))
say("summary:\n", paste(capture.output(print(summ)), collapse = "\n"), sep = "")
say("DONE")
