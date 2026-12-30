# Annotation validation against an independent reference (2026-12-22).
# Question: do the 11 marker-score-argmax coarse labels of the BP cohort map
# onto the expected cell types in the Human Protein Atlas v26.0 single-cell
# consensus (155 types)? For each BP cell type we build the mean log1p CPM
# profile from the full-cohort pseudobulk matrix, correlate (Spearman) it with
# each of 15 skin/immune HPA reference profiles, and test whether the top
# correlation is the expected lineage.
# Inputs: 04_results/full_cohort/qc2/pseudobulk_matrices.rds;
#         02_public_data/novelty_resources/hpa_sc/rna_single_cell_type.tsv
# Outputs: TableS119_annotation_reference_concordance.csv, TableS119b (rho matrix)
suppressPackageStartupMessages({library(data.table); library(Matrix)})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab  <- file.path(root, "05_report/tables")
say <- function(...) cat("[anno] ", format(Sys.time(), "%H:%M:%S"), " ", ..., "\n", sep = "")

pb <- readRDS(file.path(root, "04_results/full_cohort/qc2/pseudobulk_matrices.rds"))$pb
cts <- sort(unique(sub(".*\\|", "", colnames(pb))))
say("BP cell types: ", paste(cts, collapse = ", "))

## BP mean profiles: aggregate counts across all samples of each cell type
bp <- sapply(cts, function(ct) {
  m <- pb[, grep(paste0("\\|", ct, "$"), colnames(pb)), drop = FALSE]
  v <- Matrix::rowSums(m)
  log1p(v / sum(v) * 1e6)
})
say("BP profile dims: ", nrow(bp), " x ", ncol(bp))

## HPA v26.0 reference (155 cell types)
hpa <- fread(file.path(root, "02_public_data/novelty_resources/hpa_sc/rna_single_cell_type.tsv"))
setnames(hpa, c("Gene", "gene", "celltype", "nCPM"))
hpa_types <- c("basal keratinocytes", "suprabasal keratinocytes", "fibroblasts",
               "vascular endothelial cells", "lymphatic endothelial cells",
               "macrophages", "monocytes", "neutrophils", "mast cells", "basophils",
               "b-cells", "plasma cells", "t-cells", "nk-cells", "melanocytes")
h <- hpa[celltype %in% hpa_types]
# 1,446 (gene, celltype) pairs are duplicated across Ensembl ids sharing a symbol;
# aggregate explicitly before dcast (otherwise dcast applies length() to all cells).
h <- h[, .(nCPM = max(nCPM)), by = .(gene, celltype)]
w <- dcast(h, gene ~ celltype, value.var = "nCPM")
w <- w[!is.na(gene)]
H <- as.matrix(w[, -1, with = FALSE]); rownames(H) <- w$gene
H <- log1p(H)
say("HPA profile dims: ", nrow(H), " x ", ncol(H))

common <- intersect(rownames(bp), rownames(H))
say("common genes: ", length(common))
B <- bp[common, , drop = FALSE]; Hc <- H[common, , drop = FALSE]

rho <- suppressWarnings(cor(B, Hc, method = "spearman"))
exp_map <- list(
  Keratinocyte = c("basal keratinocytes", "suprabasal keratinocytes"),
  Fibroblast = c("fibroblasts"),
  Endothelial = c("vascular endothelial cells", "lymphatic endothelial cells"),
  Macrophage_DC = c("macrophages", "monocytes"),
  Neutrophil = c("neutrophils"), Mast = c("mast cells"), Basophil = c("basophils"),
  B_cell = c("b-cells"), Plasma_cell = c("plasma cells"),
  CD4_T = c("t-cells"), NK = c("nk-cells"))

out <- do.call(rbind, lapply(cts, function(ct) {
  r <- rho[ct, ]
  top <- names(which.max(r))
  exp <- exp_map[[ct]]
  r_exp <- max(r[exp])
  r_other <- if (length(setdiff(names(r), exp))) max(r[setdiff(names(r), exp)]) else NA
  data.table(celltype = ct, n_genes = length(common),
             hpa_top1 = top, rho_top1 = round(max(r), 4),
             expected_set = paste(exp, collapse = ";"),
             rho_expected_max = round(r_exp, 4),
             rho_best_nonexpected = round(r_other, 4),
             delta = round(max(r) - r_other, 4),
             top1_is_expected = top %in% exp)
}))
fwrite(out, file.path(tab, "TableS119_annotation_reference_concordance.csv"))
fwrite(cbind(celltype = rownames(rho), as.data.table(round(rho, 4))),
       file.path(tab, "TableS119b_annotation_reference_rho_matrix.csv"))
say("wrote TableS119 / TableS119b")
print(out)
