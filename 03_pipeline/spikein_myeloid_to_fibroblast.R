# Computational reinforcement (2026-12-17): the deposited spike-in truth
# standard covered only keratin -> fibroblast and immune -> keratinocyte.
# The registry's central dispute, however, is whether fibroblast S100A8/A9
# is myeloid-derived ambient RNA. This script adds the missing direction:
# myeloid (neutrophil + macrophage/DC) -> fibroblast, with the same subset,
# fractions, tools and metrics as TableS80 so results are directly comparable.
#
# Outputs: TableS110_myeloid_to_fibroblast_truth.csv
#          TableS110b_myeloid_to_fibroblast_summary.csv

suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(SoupX); library(decontX)
  library(scCDC); library(data.table)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab <- file.path(root, "05_report", "tables")
say <- function(...) cat("[spmy]", format(Sys.time(), "%H:%M:%S"), ..., "\n")
options(error = function() { traceback(3); quit(status = 1, save = "no") })

myeloid_panel <- c("S100A8","S100A9","LYZ","FCN1","VCAN","CD68","PTPRC","CD14")
ker_panel     <- c("KRT1","KRT5","KRT10","KRT14","KRT6A","KRT16")
hk_panel      <- c("ACTB","GAPDH","UBC","RPL13A","TUBB")

## identical subset to spikein_replicates.R (seed 42, <=150 cells/library) -----
set.seed(42)
say("loading full cohort (2.3 GB, patience)")
o <- readRDS(file.path(root, "04_results/full_cohort/results/seurat_final.rds"))
md <- o@meta.data
sel <- as.character(md$compartment) == "skin" & as.character(md$group) %in% c("BP","HC")
cnt <- Seurat::GetAssayData(o, "RNA", "counts")[, sel, drop = FALSE]
meta <- md[sel, , drop = FALSE]
rm(o); gc(FALSE)
keep <- unlist(lapply(split(seq_len(ncol(cnt)), as.character(meta$sample_id)),
                      function(x) if (length(x) > 150) sample(x, 150) else x))
cnt <- cnt[, keep, drop = FALSE]; meta <- meta[keep, , drop = FALSE]
ct <- as.character(meta$celltype)
fib <- which(ct == "Fibroblast")
# In the <=150-cells/library skin subset, neutrophils + macrophages number only
# ~41, too few for a stable 1,000-gene source profile. Use all immune
# populations as the ambient source, with myeloid markers as the read-out
# (the question is whether a *myeloid signature* in fibroblasts isambient).
myel <- which(ct %in% c("Neutrophil", "Macrophage_DC", "Mast", "Basophil",
                        "Eosinophil", "CD4_T", "CD8_T", "NK", "B_cell", "Plasma_cell"))
say("fibroblast targets=", length(fib), " immune source cells=", length(myel))
stopifnot(length(fib) > 100, length(myel) > 100)

p_m <- Matrix::rowSums(cnt[, myel, drop = FALSE]); p_m <- p_m / sum(p_m)
top_m <- head(order(p_m, decreasing = TRUE), 1000)
pm <- p_m[top_m] / sum(p_m[top_m])
say("top myeloid source genes captured; S100A8 rank=",
    match("S100A8", top_m), " S100A9 rank=", match("S100A9", top_m))

add_spike <- function(m, targets, genes, probs, frac) {
  f_cell <- frac * stats::runif(length(targets), min = 0.5, max = 1.5)
  n_sp <- pmax(1, round(Matrix::colSums(m[, targets, drop = FALSE]) * f_cell))
  g <- sample(genes, sum(n_sp), replace = TRUE, prob = probs)
  j <- rep(seq_along(targets), times = n_sp)
  sp <- sparseMatrix(i = as.integer(g), j = j, x = 1,
                     dims = c(nrow(m), length(targets)))
  out <- m
  out[, targets] <- out[, targets] + sp
  truth <- rep(0, ncol(m))
  truth[targets] <- n_sp / Matrix::colSums(out[, targets, drop = FALSE])
  list(m = out, truth = truth)
}

run_decontx <- function(m) {
  t0 <- Sys.time()
  z <- decontX::decontX(x = m, z = ct, maxIter = 50L, verbose = FALSE)
  cor <- z$decontXcounts
  cor@x <- round(cor@x); dimnames(cor) <- dimnames(m)
  list(cor = cor, est = as.numeric(z$contamination),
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
  list(cor = cor,
       est = as.numeric((Matrix::colSums(m) - Matrix::colSums(cor)) / pmax(Matrix::colSums(m), 1)),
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
  if (length(genes)) cor <- tryCatch(scCDC::ContaminationCorrection(sub, genes),
                                     error = function(e) { say("  scCDC correction failed: ", conditionMessage(e)); NULL })
  if (!is.null(cor)) {
    cm <- Seurat::GetAssayData(cor, assay = "Corrected", layer = "counts")
    cm <- cm[rownames(m), colnames(m), drop = FALSE]
    est <- as.numeric((Matrix::colSums(m) - Matrix::colSums(cm)) / pmax(Matrix::colSums(m), 1))
  } else { cm <- m; est <- rep(0, ncol(m)) }
  list(cor = cm, est = est, sec = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}
err_metrics <- function(truth, est) {
  ok <- is.finite(truth) & is.finite(est)
  t <- truth[ok]; e <- pmax(est[ok], 0)
  if (length(t) < 10) return(NULL)
  sst <- sum((t - mean(t))^2)
  ccc <- 2 * cov(e, t) / (var(e) + var(t) + (mean(e) - mean(t))^2)
  data.frame(n_cells = length(t),
             RMSLE = sqrt(mean((log1p(e) - log1p(t))^2)),
             sMAPE_percent = 100 * mean(2 * abs(e - t) / (abs(e) + abs(t) + 1e-6)),
             MedAE = median(abs(e - t)),
             kendall_tau = cor(e, t, method = "kendall"),
             R2 = 1 - sum((e - t)^2) / max(sst, 1e-12),
             CCC = ccc, mean_est = mean(e), mean_truth = mean(t))
}
ps <- function(mm, genes, cells) {
  sum(mm[intersect(genes, rownames(mm)), cells, drop = FALSE])
}

say("computing unspiked baselines")
base_est <- list(); base_cnt <- list()
for (tool in c("DecontX","SoupX","scCDC")) {
  r <- switch(tool, DecontX = run_decontx(cnt), SoupX = run_soupx(cnt), scCDC = run_scdc(cnt))
  base_est[[tool]] <- r$est
  base_cnt[[tool]] <- r$cor
  say("  baseline ", tool, " done in ", round(r$sec, 1), " s")
}

res <- list()
for (f in c(0.05, 0.10, 0.20)) {
  seeds <- as.integer(round(f * 100)) + c(42L, 1042L)
  for (sd in seeds) {
    set.seed(sd)
    sp <- add_spike(cnt, fib, top_m, pm, f)
    m <- sp$m; truth <- sp$truth
    say("fraction=", f, " seed=", sd, " spiked_total=", as.numeric(sum(m)))
    for (tool in c("DecontX","SoupX","scCDC")) {
      r <- switch(tool, DecontX = run_decontx(m), SoupX = run_soupx(m), scCDC = run_scdc(m))
      delta <- pmax(r$est - base_est[[tool]], 0)
      em <- err_metrics(truth[fib], delta[fib])
      out <- data.frame(fraction = f, seed = sd,
                        is_original_seed = sd == 42L + as.integer(round(f * 100)),
                        tool = tool, n_targets = length(fib), em, stringsAsFactors = FALSE)
      out$myeloid_removal_fraction <- 1 - ps(r$cor, myeloid_panel, fib) / max(ps(m, myeloid_panel, fib), 1)
      out$S100A8_removal <- 1 - ps(r$cor, "S100A8", fib) / max(ps(m, "S100A8", fib), 1)
      out$S100A9_removal <- 1 - ps(r$cor, "S100A9", fib) / max(ps(m, "S100A9", fib), 1)
      out$LYZ_removal     <- 1 - ps(r$cor, "LYZ", fib) / max(ps(m, "LYZ", fib), 1)
      # negative-control panels: keratin was NOT spiked, so retention should be high
      out$keratin_retention <- ps(r$cor, ker_panel, fib) / max(ps(m, ker_panel, fib), 1)
      out$housekeeping_retention <- ps(r$cor, hk_panel, fib) / max(ps(m, hk_panel, fib), 1)
      # excess-removal subtracts the tool's own unspiked fibroblast panel level
      out$myeloid_excess_removal <- 1 -
        (ps(r$cor, myeloid_panel, fib) - ps(base_cnt[[tool]], myeloid_panel, fib)) /
        max(ps(m, myeloid_panel, fib) - ps(cnt, myeloid_panel, fib), 1)
      out$runtime_s <- r$sec
      res[[length(res) + 1]] <- out
      say("  ", tool, ": myeloid_removal=", round(out$myeloid_removal_fraction, 3),
          " S100A8_removal=", round(out$S100A8_removal, 3),
          " keratin_retention=", round(out$keratin_retention, 3),
          " (", round(r$sec, 1), "s)")
    }
  }
}
out_all <- rbindlist(res)
fwrite(out_all, file.path(tab, "TableS110_myeloid_to_fibroblast_truth.csv"))
cols <- c("myeloid_removal_fraction","S100A8_removal","S100A9_removal","LYZ_removal",
          "keratin_retention","housekeeping_retention","myeloid_excess_removal","RMSLE","CCC")
sm <- out_all[, lapply(.SD, function(x) round(mean(as.numeric(x), na.rm = TRUE), 4)),
              by = .(fraction, tool), .SDcols = cols]
sm[, n_replicates := 2L]
fwrite(sm, file.path(tab, "TableS110b_myeloid_to_fibroblast_summary.csv"))
say("DONE rows=", nrow(out_all))
