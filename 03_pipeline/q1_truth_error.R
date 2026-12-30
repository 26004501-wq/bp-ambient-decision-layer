# Q1-aligned per-cell truth-error and robustness benchmark (v14).
#
# Gap addressed: our v13 spike-in standard (TableS37/S38) reported only the
# mean estimated contamination and the aggregate keratin-read removal for
# DecontX. Janssen 2023, scCDC 2024 and Nie 2026 all quantify per-cell
# estimation error (RMSLE, sMAPE, MedAE, Kendall tau, R^2, CCC), compare
# multiple correctors against the same truth, and report robustness across
# contamination levels / cell numbers / sequencing depth plus runtime.
#
# Design: within-sample synthetic spike-in in the BP/HC skin subset used for
# TableS37 (<=150 cells/library, seed 42), fractions 0/0.05/0.10/0.20.
# For every tool and fraction we estimate per-cell contamination; the
# delta against that tool's own unspiked (f=0) estimate is compared with the
# known added fraction. This removes dependence on an assumed baseline.
# Correctors: DecontX, reduced-mode SoupX, scCDC (gene-specific).
#
# Outputs: TableS76_q1_truth_error.csv, TableS77_q1_truth_panels.csv,
#          TableS78_q1_runtime.csv

suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(SoupX); library(decontX)
  library(scCDC); library(data.table)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab <- file.path(root, "05_report/tables")
say <- function(...) cat("[q1truth]", format(Sys.time(), "%H:%M:%S"), ..., "\n")
options(error = function() { traceback(3); quit(status = 1, save = "no") })
set.seed(42)

ker_panel <- c("KRT1","KRT5","KRT10","KRT14","KRT6A","KRT16")
imm_panel <- c("PTPRC","CD3D","LYZ")
hk_panel  <- c("ACTB","GAPDH","UBC","RPL13A","TUBB")

say("loading full cohort")
o <- readRDS(file.path(root, "04_results/full_cohort/results/seurat_final.rds"))
md <- o@meta.data
sel <- as.character(md$compartment) == "skin" & as.character(md$group) %in% c("BP", "HC")
cnt <- Seurat::GetAssayData(o, "RNA", "counts")[, sel, drop = FALSE]
meta <- md[sel, , drop = FALSE]
ct <- as.character(meta$celltype)
sid <- as.character(meta$sample_id)
rm(o); gc(FALSE)
keep <- unlist(lapply(split(seq_len(ncol(cnt)), sid),
                      function(x) if (length(x) > 150) sample(x, 150) else x))
cnt <- cnt[, keep, drop = FALSE]; meta <- meta[keep, , drop = FALSE]
ct <- ct[keep]; sid <- sid[keep]
fib <- which(ct == "Fibroblast"); ker <- which(ct == "Keratinocyte")
say("cells=", ncol(cnt), " fib=", length(fib), " ker=", length(ker))

p_ker <- Matrix::rowSums(cnt[, ker, drop = FALSE]); p_ker <- p_ker / sum(p_ker)
imm_cells <- which(ct %in% c("CD4_T","CD8_T","Macrophage_DC","NK","B_cell","Plasma_cell"))
p_imm <- Matrix::rowSums(cnt[, imm_cells, drop = FALSE]); p_imm <- p_imm / sum(p_imm)
top_ker <- head(order(p_ker, decreasing = TRUE), 1000)
top_imm <- head(order(p_imm, decreasing = TRUE), 1000)
pk <- p_ker[top_ker] / sum(p_ker[top_ker]); pi <- p_imm[top_imm] / sum(p_imm[top_imm])

add_spike_truth <- function(m, targets, genes, probs, frac) {
  # Per-cell jitter is essential: a constant added fraction gives zero truth
  # variance, making Kendall tau, R^2 and CCC undefined. Each target cell
  # receives a draw from U(0.5, 1.5) x the nominal fraction, and the realised
  # fraction (spiked reads / final counts) is used as its truth value.
  f_cell <- frac * stats::runif(length(targets), min = 0.5, max = 1.5)
  n_sp <- pmax(1, round(Matrix::colSums(m[, targets, drop = FALSE]) * f_cell))
  g <- sample(genes, sum(n_sp), replace = TRUE, prob = probs)
  j <- rep(seq_along(targets), times = n_sp)
  sp <- sparseMatrix(i = as.integer(g), j = as.integer(j), x = 1,
                     dims = c(nrow(m), length(targets)))
  out <- m
  out[, targets] <- out[, targets] + sp
  truth <- rep(0, ncol(m)); truth[targets] <- n_sp / Matrix::colSums(out[, targets, drop = FALSE])
  list(m = out, truth = truth)
}

## ---- tool wrappers -------------------------------------------------------
run_decontx <- function(m) {
  t0 <- Sys.time()
  z <- decontX::decontX(x = m, z = ct, maxIter = 50L, verbose = FALSE)
  cor <- z$decontXcounts
  cor@x <- round(cor@x)
  dimnames(cor) <- dimnames(m)
  est <- as.numeric(z$contamination)
  list(cor = cor, est = est,
       sec = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}
run_soupx <- function(m) {
  t0 <- Sys.time()
  sc <- SoupChannel(tod = m, toc = m, calcSoupProfile = FALSE)
  tot <- Matrix::rowSums(m); prof <- tot / sum(tot); prof[is.na(prof)] <- 0
  sc$soupProfile <- data.frame(est = prof, counts = as.numeric(tot))
  sc <- setClusters(sc, ct)
  sc <- autoEstCont(sc, tfidfMin = 1, soupQuantile = 0.9, doPlot = FALSE, verbose = FALSE)
  cor <- adjustCounts(sc, method = "subtraction", roundToInt = TRUE, verbose = 0)
  dimnames(cor) <- dimnames(m)
  rho_raw <- sc$fit$rhoEst   # SoupX 1.6.2 stores it in fit$rhoEst
  rho <- suppressWarnings(as.numeric(unlist(rho_raw))[1])
  if (!is.finite(rho)) rho <- 0.01
  # per-cell removed fraction is the operationally comparable estimate
  est <- as.numeric((Matrix::colSums(m) - Matrix::colSums(cor)) / pmax(Matrix::colSums(m), 1))
  list(cor = cor, est = est, rho = rho,
       sec = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}
run_scdc <- function(m) {
  t0 <- Sys.time()
  sub <- CreateSeuratObject(counts = m, meta.data = as.data.frame(meta))
  Idents(sub) <- factor(gsub("_", "-", ct))
  gcg <- tryCatch(scCDC::ContaminationDetection(sub, sample_name = "spiked"),
                  error = function(e) { say("  scCDC detection failed: ", conditionMessage(e)); NULL })
  genes <- if (is.null(gcg)) character() else rownames(gcg)
  cor <- NULL
  if (length(genes)) {
    cor <- tryCatch(scCDC::ContaminationCorrection(sub, genes),
                    error = function(e) { say("  scCDC correction failed: ", conditionMessage(e)); NULL })
  }
  if (!is.null(cor)) {
    cm <- Seurat::GetAssayData(cor, assay = "Corrected", layer = "counts")
    cm <- cm[rownames(m), colnames(m), drop = FALSE]
    est <- as.numeric((Matrix::colSums(m) - Matrix::colSums(cm)) / pmax(Matrix::colSums(m), 1))
  } else {
    cm <- m; est <- rep(0, ncol(m))
  }
  list(cor = cm, est = est, n_gcg = length(genes),
       sec = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}

err_metrics <- function(truth, est) {
  ok <- is.finite(truth) & is.finite(est)
  t <- truth[ok]; e <- pmax(est[ok], 0)
  if (length(t) < 10) return(NULL)
  sst <- sum((t - mean(t))^2)
  ccc <- 2 * cov(e, t) / (var(e) + var(t) + (mean(e) - mean(t))^2)
  data.frame(
    n_cells = length(t),
    RMSLE = sqrt(mean((log1p(e) - log1p(t))^2)),
    sMAPE_percent = 100 * mean(2 * abs(e - t) / (abs(e) + abs(t) + 1e-6)),
    MedAE = median(abs(e - t)),
    kendall_tau = cor(e, t, method = "kendall"),
    R2 = 1 - sum((e - t)^2) / max(sst, 1e-12),
    CCC = ccc,
    mean_est = mean(e), mean_truth = mean(t),
    stringsAsFactors = FALSE)
}

fractions <- c(0, 0.05, 0.10, 0.20)
res <- list(); pan <- list(); tim <- list(); base <- list()
for (f in fractions) {
  set.seed(42 + as.integer(round(f * 100)))
  if (f == 0) {
    m <- cnt; truth <- rep(0, ncol(cnt))
  } else {
    sp <- add_spike_truth(cnt, fib, top_ker, pk, f)
    m <- sp$m; truth <- sp$truth
    sp2 <- add_spike_truth(m, ker, top_imm, pi, f)
    m <- sp2$m; truth <- pmax(truth, sp2$truth)
  }
  say("fraction=", f, " total=", as.numeric(sum(m)))
  for (tool in c("DecontX", "SoupX", "scCDC")) {
    r <- switch(tool, DecontX = run_decontx(m), SoupX = run_soupx(m), scCDC = run_scdc(m))
    if (f == 0) {
      base[[tool]] <- r$est
      next
    }
    delta <- pmax(r$est - base[[tool]], 0)
    idx <- c(fib, ker)
    em <- err_metrics(truth[idx], delta[idx])
    if (!is.null(em)) {
      em$fraction <- f; em$tool <- tool
      em$target_cells <- length(idx)
      res[[length(res)+1]] <- em
    }
    ker_raw <- sum(m[intersect(ker_panel, rownames(m)), fib, drop = FALSE])
    ker_cor <- sum(r$cor[intersect(ker_panel, rownames(r$cor)), fib, drop = FALSE])
    imm_raw <- sum(m[intersect(imm_panel, rownames(m)), ker, drop = FALSE])
    imm_cor <- sum(r$cor[intersect(imm_panel, rownames(r$cor)), ker, drop = FALSE])
    hk_raw <- sum(m[intersect(hk_panel, rownames(m)), , drop = FALSE])
    hk_cor <- sum(r$cor[intersect(hk_panel, rownames(r$cor)), , drop = FALSE])
    pan[[length(pan)+1]] <- data.frame(
      fraction = f, tool = tool,
      keratin_in_fibroblasts_raw = as.numeric(ker_raw),
      keratin_in_fibroblasts_corrected = as.numeric(ker_cor),
      keratin_removal_fraction = 1 - as.numeric(ker_cor) / max(as.numeric(ker_raw), 1),
      immune_in_keratinocytes_raw = as.numeric(imm_raw),
      immune_in_keratinocytes_corrected = as.numeric(imm_cor),
      immune_removal_fraction = 1 - as.numeric(imm_cor) / max(as.numeric(imm_raw), 1),
      housekeeping_retention = as.numeric(hk_cor) / max(as.numeric(hk_raw), 1),
      stringsAsFactors = FALSE)
    tim[[length(tim)+1]] <- data.frame(fraction = f, tool = tool,
                                       seconds = r$sec,
                                       rho_or_gcg = if (tool == "SoupX") r$rho else if (tool == "scCDC") r$n_gcg else NA_real_,
                                       stringsAsFactors = FALSE)
    say("  ", tool, ": RMSLE=", round(em$RMSLE, 4), " CCC=", round(em$CCC, 4),
        " ker_removal=", round(1 - as.numeric(ker_cor)/max(as.numeric(ker_raw),1), 3))
  }
  rm(m); gc(FALSE)
}
fwrite(do.call(rbind, res), file.path(tab, "TableS76_q1_truth_error.csv"))
fwrite(do.call(rbind, pan), file.path(tab, "TableS77_q1_truth_panels.csv"))
fwrite(do.call(rbind, tim), file.path(tab, "TableS78_q1_runtime.csv"))
say("DONE")
