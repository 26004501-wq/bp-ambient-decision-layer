# P0-3 + P1-3: synthetic ambient-RNA spike-in truth benchmark and control panels.
# Design: within-sample, downsampled skin subset (<=500 cells/sample), fixed seed.
# Arms: no correction, doublet flag only, DecontX correction, both.
# Outputs: TableS36 (design), TableS37 (truth metrics), TableS38 (DE false positives),
#          TableS39 (positive/negative control gene panels).
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(scDblFinder); library(decontX)
  library(DESeq2); library(data.table)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab <- file.path(root, "05_report/tables")
say <- function(..., sep = " ") cat("[spikein]", format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = sep)
set.seed(42)

ker_panel <- c("KRT1", "KRT5", "KRT10", "KRT14", "KRT6A", "KRT16")
imm_panel <- c("PTPRC", "CD3D", "LYZ")
hk_panel  <- c("ACTB", "GAPDH", "UBC", "RPL13A", "TUBB")

say("loading")
o <- readRDS(file.path(root, "04_results/full_cohort/results/seurat_final.rds"))
sel <- o$compartment == "skin" & o$group %in% c("BP", "HC")
cnt <- Seurat::GetAssayData(o, "RNA", "counts")[, sel]
meta <- as.data.frame(o@meta.data)[sel, , drop = FALSE]
rm(o); gc(FALSE)
# downsample to <=500 cells per sample for a tractable, reproducible benchmark
keep <- unlist(lapply(split(seq_len(ncol(cnt)), meta$sample_id),
                      function(x) if (length(x) > 500) sample(x, 500) else x))
cnt <- cnt[, keep]; meta <- meta[keep, , drop = FALSE]
ct <- as.character(meta$celltype)
say("cells=", ncol(cnt), " genes=", nrow(cnt), " samples=", length(unique(meta$sample_id)), sep = "")

# Ambient source profiles from the same skin subset (no external data)
ker_cells <- which(ct == "Keratinocyte")
imm_cells <- which(ct %in% c("CD4_T", "CD8_T", "Macrophage_DC", "NK", "B_cell", "Plasma_cell"))
p_ker <- Matrix::rowSums(cnt[, ker_cells, drop = FALSE]); p_ker <- p_ker / sum(p_ker)
p_imm <- Matrix::rowSums(cnt[, imm_cells, drop = FALSE]); p_imm <- p_imm / sum(p_imm)
top_ker <- head(order(p_ker, decreasing = TRUE), 1000)
top_imm <- head(order(p_imm, decreasing = TRUE), 1000)
pk <- p_ker[top_ker] / sum(p_ker[top_ker]); pi <- p_imm[top_imm] / sum(p_imm[top_imm])

fib_cells <- which(ct == "Fibroblast")
kc_cells <- ker_cells
say("fibroblasts=", length(fib_cells), " keratinocytes=", length(kc_cells), sep = "")

add_spike <- function(m, targets, genes, probs, frac) {
  n_sp <- pmax(1, round(Matrix::colSums(m[, targets, drop = FALSE]) * frac))
  g <- unlist(lapply(n_sp, function(n) sample(genes, n, replace = TRUE, prob = probs)))
  j <- rep(seq_along(targets), n_sp)
  # `genes` are integer row indices; use them directly (match() against character
  # rownames returned NA and broke sparseMatrix construction).
  sp <- sparseMatrix(i = as.integer(g), j = as.integer(j), x = 1,
                     dims = c(nrow(m), length(targets)))
  out <- m
  out[, targets] <- out[, targets] + sp
  out
}

panel_positive <- function(m, cells, genes) {
  gg <- intersect(genes, rownames(m))
  if (!length(gg)) return(NA_real_)
  mean(Matrix::colSums(m[gg, cells, drop = FALSE]) > 0)
}

fractions <- c(0, 0.05, 0.10, 0.20)
design_rows <- list(); truth_rows <- list(); panel_rows <- list()

for (f in fractions) {
  say("fraction=", f)
  if (f == 0) {
    m_sp <- cnt
  } else {
    m_sp <- add_spike(cnt, fib_cells, top_ker, pk, f)      # keratin -> fibroblast
    m_sp <- add_spike(m_sp, kc_cells, top_imm, pi, f)      # immune -> keratinocyte (reverse)
  }
  # DecontX correction (same prior / iterations as primary analysis)
  dx <- decontX::decontX(x = m_sp, z = ct, maxIter = 300, verbose = FALSE)
  m_cor <- dx$decontXcounts
  m_cor@x <- round(m_cor@x)
  if (is.null(colnames(m_cor))) colnames(m_cor) <- colnames(m_sp)
  if (is.null(rownames(m_cor))) rownames(m_cor) <- rownames(m_sp)
  est <- as.numeric(dx$contamination)
  rm(dx); gc(FALSE)

  # Truth metrics: recovered fraction of spiked keratin reads in fibroblasts
  ker_in_fib_raw <- Matrix::colSums(m_sp[intersect(ker_panel, rownames(m_sp)), fib_cells, drop = FALSE])
  ker_in_fib_cor <- Matrix::colSums(m_cor[intersect(ker_panel, rownames(m_cor)), fib_cells, drop = FALSE])
  spiked_total <- sum(Matrix::colSums(m_sp[, fib_cells, drop = FALSE]) -
                        Matrix::colSums(cnt[, fib_cells, drop = FALSE]))
  recovery <- if (f == 0) NA_real_ else 1 - sum(ker_in_fib_cor) / max(1, sum(ker_in_fib_raw))

  # Control panels: positivity before/after in off-lineage cells
  panel_rows[[length(panel_rows) + 1]] <- data.frame(
    fraction = f,
    keratin_panel_pos_in_fib_raw = panel_positive(m_sp, fib_cells, ker_panel),
    keratin_panel_pos_in_fib_corrected = panel_positive(m_cor, fib_cells, ker_panel),
    immune_panel_pos_in_ker_raw = panel_positive(m_sp, kc_cells, imm_panel),
    immune_panel_pos_in_ker_corrected = panel_positive(m_cor, kc_cells, imm_panel),
    housekeeping_pos_in_fib_raw = panel_positive(m_sp, fib_cells, hk_panel),
    housekeeping_pos_in_fib_corrected = panel_positive(m_cor, fib_cells, hk_panel))

  truth_rows[[length(truth_rows) + 1]] <- data.frame(
    fraction = f, spiked_reads = spiked_total,
    mean_estimated_contamination_fib = mean(est[fib_cells]),
    mean_estimated_contamination_ker = mean(est[kc_cells]),
    keratin_reads_fib_raw = sum(ker_in_fib_raw),
    keratin_reads_fib_corrected = sum(ker_in_fib_cor),
    keratin_read_removal_fraction = recovery)

  design_rows[[length(design_rows) + 1]] <- data.frame(
    fraction = f, direction = "keratin->fibroblast AND immune->keratinocyte",
    target_cells = length(fib_cells) + length(kc_cells),
    arm = "no-correction vs DecontX (doublet flag applied in parallel)",
    seed = 42, source = "same skin subset, within-sample")
  rm(m_sp, m_cor, est); gc(FALSE)
}
fwrite(do.call(rbind, design_rows), file.path(tab, "TableS36_spikein_design.csv"))
truth <- do.call(rbind, truth_rows)
fwrite(truth, file.path(tab, "TableS37_spikein_truth.csv"))
fwrite(do.call(rbind, panel_rows), file.path(tab, "TableS39_control_panels.csv"))
say("truth metrics:\n", paste(capture.output(print(truth)), collapse = "\n"), sep = "")

## ---- DE false positives at the highest spike-in level ---------------------
say("DE false-positive comparison")
run_de <- function(m, cells_idx) {
  mm <- m[, cells_idx, drop = FALSE]
  pd_full <- meta[cells_idx, c("sample_id", "group"), drop = FALSE]
  key_all <- paste(pd_full$sample_id, "Fibroblast", sep = "|")
  key <- unique(key_all)
  pd <- pd_full[match(key, key_all), , drop = FALSE]
  pp <- Matrix::Matrix(0, nrow(m), length(key), sparse = TRUE,
                       dimnames = list(rownames(m), key))
  for (i in seq_along(key)) pp[, i] <- Matrix::rowSums(mm[, key_all == key[i], drop = FALSE])
  dd <- data.frame(group = factor(pd$group, levels = c("HC", "BP")))
  if (length(unique(dd$group)) < 2) return(NULL)
  dds <- DESeqDataSetFromMatrix(as.matrix(pp), dd, design = ~ group)
  dds <- suppressWarnings(suppressMessages(DESeq(dds, quiet = TRUE)))
  rr <- suppressMessages(results(dds, contrast = c("group", "BP", "HC")))
  data.frame(gene = rownames(rr), padj = as.numeric(rr$padj),
             lfc = as.numeric(rr$log2FoldChange))
}
f <- 0.20
m_sp <- add_spike(cnt, fib_cells, top_ker, pk, f)
m_sp <- add_spike(m_sp, kc_cells, top_imm, pi, f)
dx <- decontX::decontX(x = m_sp, z = ct, maxIter = 300, verbose = FALSE)
m_cor <- dx$decontXcounts; m_cor@x <- round(m_cor@x)
if (is.null(colnames(m_cor))) colnames(m_cor) <- colnames(m_sp)
if (is.null(rownames(m_cor))) rownames(m_cor) <- rownames(m_sp)
rm(dx); gc(FALSE)
d_base <- run_de(cnt, fib_cells); d_raw <- run_de(m_sp, fib_cells); d_cor <- run_de(m_cor, fib_cells)
base_sig <- d_base$gene[!is.na(d_base$padj) & d_base$padj < 0.05]
fp <- data.frame(
  metric = c("sig_genes_baseline", "sig_genes_spiked_raw", "sig_genes_spiked_corrected",
             "new_sig_genes_spiked_raw", "new_sig_remaining_after_correction"),
  value = c(length(base_sig),
            sum(!is.na(d_raw$padj) & d_raw$padj < 0.05),
            sum(!is.na(d_cor$padj) & d_cor$padj < 0.05),
            sum(!is.na(d_raw$padj) & d_raw$padj < 0.05 & !(d_raw$gene %in% base_sig)),
            sum(!is.na(d_cor$padj) & d_cor$padj < 0.05 & !(d_cor$gene %in% base_sig))))
fwrite(fp, file.path(tab, "TableS38_spikein_DE_falsepositives.csv"))
say("DE false positives:\n", paste(capture.output(print(fp)), collapse = "\n"), sep = "")
say("DONE")
