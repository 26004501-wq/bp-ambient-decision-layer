# P1 (top-journal path B-7): spike-in BIOLOGICAL REPLICATES + subset harmonisation.
#
# Gap addressed: every spike-in fraction was a single random implementation,
# so headline numbers ("50.1% removal at 20%") carried no replicate spread.
# Also resolves the TableS36 (1,619) vs TableS76 (1,644) target discrepancy:
# the two v13/v14 scripts drew independent stratified subsets. This script
# re-derives the subset with EXACTLY the v14 code path (same RNG sequence,
# seed 42), so the replicate runs are harmonised with TableS76 by
# construction; fib/ker target counts are recorded explicitly.
#
# Design: fractions 0.05/0.10/0.20; per fraction the original implementation
# seed (42 + 100*f, i.e. 47/52/62 -- reproduces TableS76 exactly) plus three
# NEW independent implementation seeds (+1000/+2000/+3000). Each run: spike,
# correct with DecontX / reduced-mode SoupX / scCDC, compare against each
# tool's own unspiked estimate (baseline recomputed once, seed 42).
#
# Outputs: TableS80_spikein_replicates.csv (per-run truth metrics + panels)

suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(SoupX); library(decontX)
  library(scCDC); library(data.table)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab  <- file.path(root, "05_report/tables")
say <- function(...) cat("[sprep]", format(Sys.time(), "%H:%M:%S"), ..., "\n")
options(error = function() { traceback(3); quit(status = 1, save = "no") })

ker_panel <- c("KRT1","KRT5","KRT10","KRT14","KRT6A","KRT16")
imm_panel <- c("PTPRC","CD3D","LYZ")
hk_panel  <- c("ACTB","GAPDH","UBC","RPL13A","TUBB")

## ---- rebuild the EXACT v14 subset (same code path as q1_truth_error.R) ------
set.seed(42)
say("loading full cohort (2.3 GB, patience)")
o <- readRDS(file.path(root, "04_results/full_cohort/results/seurat_final.rds"))
md <- o@meta.data
sel <- as.character(md$compartment) == "skin" & as.character(md$group) %in% c("BP", "HC")
cnt <- Seurat::GetAssayData(o, "RNA", "counts")[, sel, drop = FALSE]
meta <- md[sel, , drop = FALSE]
ct <- as.character(meta$celltype); sid <- as.character(meta$sample_id)
rm(o); gc(FALSE)
keep <- unlist(lapply(split(seq_len(ncol(cnt)), sid),
                      function(x) if (length(x) > 150) sample(x, 150) else x))
cnt <- cnt[, keep, drop = FALSE]; meta <- meta[keep, , drop = FALSE]
ct <- ct[keep]; sid <- sid[keep]
fib <- which(ct == "Fibroblast"); ker <- which(ct == "Keratinocyte")
say("cells=", ncol(cnt), " fib=", length(fib), " ker=", length(ker),
    " (harmonised with TableS76 target_cells=1644 if fib+ker=1644)")

p_ker <- Matrix::rowSums(cnt[, ker, drop = FALSE]); p_ker <- p_ker / sum(p_ker)
imm_cells <- which(ct %in% c("CD4_T","CD8_T","Macrophage_DC","NK","B_cell","Plasma_cell"))
p_imm <- Matrix::rowSums(cnt[, imm_cells, drop = FALSE]); p_imm <- p_imm / sum(p_imm)
top_ker <- head(order(p_ker, decreasing = TRUE), 1000)
top_imm <- head(order(p_imm, decreasing = TRUE), 1000)
pk <- p_ker[top_ker] / sum(p_ker[top_ker]); pi <- p_imm[top_imm] / sum(p_imm[top_imm])

add_spike_truth <- function(m, targets, genes, probs, frac) {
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
  if (length(genes)) {
    cor <- tryCatch(scCDC::ContaminationCorrection(sub, genes),
                    error = function(e) { say("  scCDC correction failed: ", conditionMessage(e)); NULL })
  }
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

## ---- baseline (unspiked) per tool, once -------------------------------------
say("computing per-tool unspiked baselines")
base <- list()
for (tool in c("DecontX", "SoupX", "scCDC")) {
  r <- switch(tool, DecontX = run_decontx(cnt), SoupX = run_soupx(cnt), scCDC = run_scdc(cnt))
  base[[tool]] <- r$est
  say("  baseline", tool, "done in", round(r$sec, 1), "s")
}

## ---- replicates --------------------------------------------------------------
res <- list()
for (f in c(0.05, 0.10, 0.20)) {
  seeds <- as.integer(round(f * 100)) + c(42L, 1042L, 2042L, 3042L)
  for (sd in seeds) {
    set.seed(sd)
    sp <- add_spike_truth(cnt, fib, top_ker, pk, f)
    m <- sp$m; truth <- sp$truth
    sp2 <- add_spike_truth(m, ker, top_imm, pi, f)
    m <- sp2$m; truth <- pmax(truth, sp2$truth)
    say("fraction=", f, " seed=", sd, " spiked total=", as.numeric(sum(m)))
    for (tool in c("DecontX", "SoupX", "scCDC")) {
      r <- switch(tool, DecontX = run_decontx(m), SoupX = run_soupx(m), scCDC = run_scdc(m))
      delta <- pmax(r$est - base[[tool]], 0)
      idx <- c(fib, ker)
      em <- err_metrics(truth[idx], delta[idx])
      ker_raw <- sum(m[intersect(ker_panel, rownames(m)), fib, drop = FALSE])
      ker_cor <- sum(r$cor[intersect(ker_panel, rownames(r$cor)), fib, drop = FALSE])
      imm_raw <- sum(m[intersect(imm_panel, rownames(m)), ker, drop = FALSE])
      imm_cor <- sum(r$cor[intersect(imm_panel, rownames(r$cor)), ker, drop = FALSE])
      hk_raw <- sum(m[intersect(hk_panel, rownames(m)), , drop = FALSE])
      hk_cor <- sum(r$cor[intersect(hk_panel, rownames(r$cor)), , drop = FALSE])
      out <- data.frame(fraction = f, seed = sd, is_original_seed = sd == 42L + as.integer(round(f * 100)),
                        tool = tool, n_targets = length(idx),
                        n_fib = length(fib), n_ker = length(ker),
                        em, stringsAsFactors = FALSE)
      out$keratin_removal_fraction <- 1 - as.numeric(ker_cor) / max(as.numeric(ker_raw), 1)
      out$immune_removal_fraction  <- 1 - as.numeric(imm_cor) / max(as.numeric(imm_raw), 1)
      out$housekeeping_retention   <- as.numeric(hk_cor) / max(as.numeric(hk_raw), 1)
      out$runtime_s <- r$sec
      res[[length(res) + 1]] <- out
      say("  ", tool, ": RMSLE=", round(em$RMSLE, 4), " CCC=", round(em$CCC, 4),
          " ker_removal=", round(out$keratin_removal_fraction, 3), " (", round(r$sec, 1), "s)")
    }
  }
}
out_all <- rbindlist(res)
fwrite(out_all, file.path(tab, "TableS80_spikein_replicates.csv"))
say("done; rows=", nrow(out_all))

## ---- replicate summary (mean +/- range per fraction x tool) ------------------
sm <- out_all[is_original_seed == FALSE,
              .(n_replicates = .N,
                RMSLE_mean = mean(RMSLE), RMSLE_min = min(RMSLE), RMSLE_max = max(RMSLE),
                keratin_removal_mean = mean(keratin_removal_fraction),
                keratin_removal_min = min(keratin_removal_fraction),
                keratin_removal_max = max(keratin_removal_fraction),
                housekeeping_retention_mean = mean(housekeeping_retention),
                tau_mean = mean(kendall_tau), CCC_mean = mean(CCC)),
              by = .(fraction, tool)]
orig <- out_all[is_original_seed == TRUE,
                .(fraction, tool, RMSLE_orig = RMSLE,
                  keratin_removal_orig = keratin_removal_fraction)]
sm <- merge(sm, orig, by = c("fraction", "tool"))
fwrite(sm, file.path(tab, "TableS80_spikein_replicates_summary.csv"))
say("summary:")
print(sm)
