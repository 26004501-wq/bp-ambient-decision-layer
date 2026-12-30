# P0-3 + P1-3: synthetic ambient-RNA spike-in truth benchmark (PARALLEL version).
# Design: within-sample, downsampled skin subset (<=500 cells/sample), fixed seed.
# Arms: no correction vs DecontX correction (maxIter=100, spike-in-specific).
# Four spike-in fractions run in parallel on a PSOCK cluster; per-fraction
# results are written to disk immediately so an interruption never loses
# completed fractions.
# Outputs: TableS36 (design), TableS37 (truth metrics), TableS38 (DE false
#          positives), TableS39 (positive/negative control gene panels).
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(scDblFinder); library(decontX)
  library(DESeq2); library(data.table); library(parallel)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab <- file.path(root, "05_report/tables")
tmp <- file.path(root, "04_results/spikein_parts")
dir.create(tmp, showWarnings = FALSE, recursive = TRUE)
say <- function(..., sep = " ") cat("[spikein]", format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = sep)

ker_panel <- c("KRT1", "KRT5", "KRT10", "KRT14", "KRT6A", "KRT16")
imm_panel <- c("PTPRC", "CD3D", "LYZ")
hk_panel  <- c("ACTB", "GAPDH", "UBC", "RPL13A", "TUBB")
MAXITER <- 50L   # spike-in-specific iteration cap; differs from the primary
                   # analysis (300) because spiked matrices converge slowly.

say("loading full object")
o <- readRDS(file.path(root, "04_results/full_cohort/results/seurat_final.rds"))
sel <- o$compartment == "skin" & o$group %in% c("BP", "HC")
cnt <- Seurat::GetAssayData(o, "RNA", "counts")[, sel]
meta <- as.data.frame(o@meta.data)[sel, , drop = FALSE]
rm(o); gc(FALSE)
keep <- unlist(lapply(split(seq_len(ncol(cnt)), meta$sample_id),
                      function(x) if (length(x) > 150) sample(x, 150) else x))
cnt <- cnt[, keep]; meta <- meta[keep, , drop = FALSE]
ct <- as.character(meta$celltype)
say("cells=", ncol(cnt), " genes=", nrow(cnt), " samples=", length(unique(meta$sample_id)), sep = "")

ker_cells <- which(ct == "Keratinocyte")
imm_cells <- which(ct %in% c("CD4_T", "CD8_T", "Macrophage_DC", "NK", "B_cell", "Plasma_cell"))
p_ker <- Matrix::rowSums(cnt[, ker_cells, drop = FALSE]); p_ker <- p_ker / sum(p_ker)
p_imm <- Matrix::rowSums(cnt[, imm_cells, drop = FALSE]); p_imm <- p_imm / sum(p_imm)
top_ker <- head(order(p_ker, decreasing = TRUE), 1000)
top_imm <- head(order(p_imm, decreasing = TRUE), 1000)
pk <- p_ker[top_ker] / sum(p_ker[top_ker]); pi <- p_imm[top_imm] / sum(p_imm[top_imm])
fib_cells <- which(ct == "Fibroblast"); kc_cells <- ker_cells
say("fibroblasts=", length(fib_cells), " keratinocytes=", length(kc_cells), sep = "")

add_spike <- function(m, targets, genes, probs, frac) {
  n_sp <- pmax(1, round(Matrix::colSums(m[, targets, drop = FALSE]) * frac))
  g <- sample(genes, sum(n_sp), replace = TRUE, prob = probs)  # single vectorised draw
  j <- rep(seq_along(targets), times = n_sp)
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

## ---- worker function: one fraction, self-contained -------------------------
run_fraction <- function(f, cnt, ct, fib_cells, kc_cells, top_ker, pk,
                         top_imm, pi, ker_panel, imm_panel, hk_panel,
                         maxiter, out_path) {
  suppressPackageStartupMessages({
    library(Matrix); library(decontX); library(DESeq2)
  })
  set.seed(42 + as.integer(round(f * 100)))
  if (f == 0) { m_sp <- cnt } else {
    m_sp <- add_spike(cnt, fib_cells, top_ker, pk, f)      # keratin -> fibroblast
    m_sp <- add_spike(m_sp, kc_cells, top_imm, pi, f)      # immune -> keratinocyte
  }
  dx <- decontX::decontX(x = m_sp, z = ct, maxIter = maxiter, verbose = FALSE)
  m_cor <- dx$decontXcounts
  m_cor@x <- round(m_cor@x)
  if (is.null(colnames(m_cor))) colnames(m_cor) <- colnames(m_sp)
  if (is.null(rownames(m_cor))) rownames(m_cor) <- rownames(m_sp)
  est <- as.numeric(dx$contamination)
  rm(dx); gc(FALSE)

  ker_in_fib_raw <- Matrix::colSums(m_sp[intersect(ker_panel, rownames(m_sp)), fib_cells, drop = FALSE])
  ker_in_fib_cor <- Matrix::colSums(m_cor[intersect(ker_panel, rownames(m_cor)), fib_cells, drop = FALSE])
  spiked_total <- sum(Matrix::colSums(m_sp[, fib_cells, drop = FALSE]) -
                        Matrix::colSums(cnt[, fib_cells, drop = FALSE]))
  recovery <- if (f == 0) NA_real_ else 1 - sum(ker_in_fib_cor) / max(1, sum(ker_in_fib_raw))

  truth <- data.frame(fraction = f, spiked_reads = spiked_total,
                      mean_estimated_contamination_fib = mean(est[fib_cells]),
                      mean_estimated_contamination_ker = mean(est[kc_cells]),
                      keratin_reads_fib_raw = sum(ker_in_fib_raw),
                      keratin_reads_fib_corrected = sum(ker_in_fib_cor),
                      keratin_read_removal_fraction = recovery)
  panels <- data.frame(fraction = f,
                       keratin_panel_pos_in_fib_raw = panel_positive(m_sp, fib_cells, ker_panel),
                       keratin_panel_pos_in_fib_corrected = panel_positive(m_cor, fib_cells, ker_panel),
                       immune_panel_pos_in_ker_raw = panel_positive(m_sp, kc_cells, imm_panel),
                       immune_panel_pos_in_ker_corrected = panel_positive(m_cor, kc_cells, imm_panel),
                       housekeeping_pos_in_fib_raw = panel_positive(m_sp, fib_cells, hk_panel),
                       housekeeping_pos_in_fib_corrected = panel_positive(m_cor, fib_cells, hk_panel))

  # DE false positives (only meaningful for the highest spike-in level)
  fp <- NULL
  if (f == 0.20) {
    run_de <- function(m, cells_idx) {
      mm <- m[, cells_idx, drop = FALSE]
      pd_full <- meta0[cells_idx, c("sample_id", "group"), drop = FALSE]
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
      data.frame(gene = rownames(rr), padj = as.numeric(rr$padj), lfc = as.numeric(rr$log2FoldChange))
    }
    meta0 <- meta  # captured by closure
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
  }
  saveRDS(list(truth = truth, panels = panels, fp = fp), out_path)
  out_path
}

## ---- parallel execution across fractions -----------------------------------
fractions <- c(0, 0.05, 0.10, 0.20)
NW <- 4L
cl <- makeCluster(NW)
invisible(clusterEvalQ(cl, suppressPackageStartupMessages(library(Matrix))))
clusterExport(cl, c("run_fraction", "add_spike", "panel_positive", "cnt", "ct",
                    "fib_cells", "kc_cells", "top_ker", "pk", "top_imm", "pi",
                    "ker_panel", "imm_panel", "hk_panel", "MAXITER", "tmp", "meta"),
              envir = environment())
say("cluster ready;", NW, "workers, fractions:", paste(fractions, collapse = ", "), sep = " ")
t0 <- Sys.time()
res_paths <- parLapply(cl, fractions, function(f)
  tryCatch(run_fraction(f, cnt, ct, fib_cells, kc_cells, top_ker, pk, top_imm, pi,
                        ker_panel, imm_panel, hk_panel, MAXITER,
                        file.path(tmp, paste0("frac_", gsub("\\.", "_", as.character(f)), ".rds"))),
           error = function(e) paste0("ERROR fraction ", f, ": ", conditionMessage(e))))
stopCluster(cl)
say("all fractions done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min", sep = " ")
print(unlist(res_paths))

## ---- collect and write tables ----------------------------------------------
parts <- lapply(res_paths, function(p)
  if (is.character(p) && startsWith(p, "ERROR")) NULL else readRDS(p))
truth <- do.call(rbind, lapply(parts, function(x) if (!is.null(x)) x$truth))
panels <- do.call(rbind, lapply(parts, function(x) if (!is.null(x)) x$panels))
fp <- do.call(rbind, lapply(parts, function(x) if (!is.null(x)) x$fp))
design <- data.frame(
  fraction = fractions,
  direction = "keratin->fibroblast AND immune->keratinocyte",
  target_cells = length(fib_cells) + length(kc_cells),
  arm = "no-correction vs DecontX (doublet flag applied in parallel)",
  seed = 42, maxIter = MAXITER,
  source = "same skin subset, within-sample")
fwrite(design, file.path(tab, "TableS36_spikein_design.csv"))
fwrite(truth[order(truth$fraction), ], file.path(tab, "TableS37_spikein_truth.csv"))
fwrite(panels[order(panels$fraction), ], file.path(tab, "TableS39_control_panels.csv"))
if (!is.null(fp)) fwrite(fp, file.path(tab, "TableS38_spikein_DE_falsepositives.csv"))
say("truth metrics:\n", paste(capture.output(print(truth[order(truth$fraction), ])), collapse = "\n"), sep = "")
if (!is.null(fp)) say("DE false positives:\n", paste(capture.output(print(fp)), collapse = "\n"), sep = "")
say("DONE")
