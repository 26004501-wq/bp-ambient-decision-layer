# Novel-evidence experiment (2026-12-17): cross-cohort MISMATCHED soup spike-in.
#
# Scientific question (the limitation the manuscript itself admits it cannot
# close): real ambient soup is built from the tissue being processed. The
# deposited spike-ins so far used a source profile from the SAME cohort as the
# target -- the same parametric family DecontX's mixture prior assumes -- which
# can only bound the stochastic, not the model-specific, error component.
# Here we spike a target (BP skin fibroblasts) with profiles from THREE sources:
#   matched      : BP skin keratinocytes (same cohort/tissue; positive control)
#   cross-disease: AD (GSE328048) keratinocytes from an independent cohort
#   cross-comp   : BP PBMC immune cells (wrong compartment entirely)
# If corrector behaviour changes with the source profile, the "removal" is a
# property of the assumed soup, not a property of the contaminating biology --
# a genuinely external anchor for the decision-layer claim.
#
# Readouts: removal of the spiked source-characteristic panel, retention of
# unspiked target identity panels, RMSLE/CCC against the added fraction.
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(data.table); library(SoupX)
})
ROOT <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
say <- function(...) cat("[spx] ", format(Sys.time(), "%H:%M:%S"), " ", ..., "\n", sep = "")

say("loading BP full cohort (2.4 GB, read once)")
full <- readRDS(file.path(ROOT, "04_results/full_cohort/results/seurat_final.rds"))
md <- full@meta.data
skin <- which(as.character(md$compartment) == "skin")
keep <- c()
for (s in unique(as.character(md$sample_id[skin]))) {
  idx <- skin[as.character(md$sample_id[skin]) == s]
  if (length(idx) > 150) idx <- sample(idx, 150)
  keep <- c(keep, idx)
}
cnt_all <- GetAssayData(full, "RNA", "counts")
gene_full <- rownames(cnt_all)
ct_all <- as.character(md$celltype)
pbmc_immune <- which(as.character(md$compartment) == "pbmc" &
                       ct_all %in% c("Neutrophil","Macrophage_DC","CD4_T","CD8_T","NK","B_cell"))
if (length(pbmc_immune) > 3000) pbmc_immune <- sample(pbmc_immune, 3000)
bp_pbmc_prof <- Matrix::rowSums(cnt_all[, pbmc_immune, drop = FALSE])
rm(full); gc(FALSE)

cnt <- cnt_all[, keep, drop = FALSE]
ct <- ct_all[keep]
fib <- which(ct == "Fibroblast")
ker_bp <- which(ct == "Keratinocyte")
say("target fibroblasts:", length(fib), "| BP keratinocytes:", length(ker_bp),
    "| genes:", nrow(cnt))

## cross-disease source from the AD cache (corrected expression, independent cohort)
say("loading AD field cache")
ad <- readRDS(file.path(ROOT, "04_results/field_s07_chain_v2_cache.rds"))
gene_ad <- rownames(ad$cor_dx)
common <- intersect(gene_full, gene_ad)
say("gene intersection BP<->AD:", length(common))
cnt <- cnt[common, , drop = FALSE]
ad_ker <- which(as.character(ad$ct) == "Keratinocyte")
if (length(ad_ker) > 3000) ad_ker <- sample(ad_ker, 3000)
ad_prof_all <- Matrix::rowSums(ad$cor_dx[match(common, gene_ad), ad_ker, drop = FALSE])
ad_prof_all[is.na(ad_prof_all)] <- 0
rm(ad); gc(FALSE)

bp_ker_prof <- Matrix::rowSums(cnt[, ker_bp, drop = FALSE])
bp_pbmc_prof <- bp_pbmc_prof[match(common, gene_full)]

make_prof <- function(raw, topn = 1000L) {
  p <- pmax(as.numeric(raw), 0)
  p[is.na(p)] <- 0
  ord <- order(p, decreasing = TRUE)[seq_len(min(topn, length(p)))]
  ord <- ord[p[ord] > 0]
  list(idx = ord, genes = common[ord], probs = p[ord] / sum(p[ord]))
}
src <- list(
  matched_BP_keratinocyte = make_prof(bp_ker_prof),
  mismatched_AD_keratinocyte = make_prof(ad_prof_all),
  mismatched_BP_PBMC_immune = make_prof(bp_pbmc_prof)
)
for (nm in names(src)) say("source ", nm, ": top gene ", src[[nm]]$genes[1])

add_spike <- function(m, targets, idx, probs, frac, seed) {
  set.seed(seed)
  f_cell <- frac * stats::runif(length(targets), 0.5, 1.5)
  n_sp <- pmax(1, round(Matrix::colSums(m[, targets, drop = FALSE]) * f_cell))
  g <- sample(idx, sum(n_sp), replace = TRUE, prob = probs)
  stopifnot(!anyNA(g), all(g >= 1), all(g <= nrow(m)))
  j <- rep(seq_along(targets), times = n_sp)
  sp <- sparseMatrix(i = g, j = j, x = 1,
                     dims = c(nrow(m), length(targets)))
  out <- m; out[, targets] <- out[, targets] + sp
  truth <- rep(0, ncol(m))
  truth[targets] <- n_sp / Matrix::colSums(out[, targets, drop = FALSE])
  list(m = out, truth = truth, spiked_idx = g)
}

run_decontx <- function(m) {
  t0 <- Sys.time()
  z <- decontX::decontX(x = m, z = ct, maxIter = 50L, verbose = FALSE)
  cor <- z$decontXcounts; cor@x <- round(cor@x); dimnames(cor) <- dimnames(m)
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
err_metrics <- function(truth, est) {
  ok <- is.finite(truth) & is.finite(est)
  t <- truth[ok]; e <- pmax(est[ok], 0)
  if (length(t) < 10) return(NULL)
  sst <- sum((t - mean(t))^2)
  ccc <- 2 * cov(e, t) / (var(e) + var(t) + (mean(e) - mean(t))^2)
  data.frame(n_cells = length(t),
             RMSLE = sqrt(mean((log1p(e) - log1p(t))^2)),
             MedAE = median(abs(e - t)),
             kendall_tau = cor(e, t, method = "kendall"),
             R2 = 1 - sum((e - t)^2) / max(sst, 1e-12),
             CCC = ccc, mean_est = mean(e), mean_truth = mean(t))
}
ps <- function(mm, genes, cells) sum(mm[intersect(genes, rownames(mm)), cells, drop = FALSE])

## unspiked baselines
say("computing unspiked baselines")
base_est <- list(); base_cnt <- list()
for (tool in c("DecontX","SoupX")) {
  r <- switch(tool, DecontX = run_decontx(cnt), SoupX = run_soupx(cnt))
  base_est[[tool]] <- r$est; base_cnt[[tool]] <- r$cor
  say("  baseline ", tool, " done (", round(r$sec,1), "s)")
}

myel_panel <- intersect(c("S100A8","S100A9","LYZ","FCN1","VCAN","CD68","PTPRC","CD14"), common)
ker_panel  <- intersect(c("KRT1","KRT5","KRT10","KRT14","KRT6A","KRT16"), common)
hk_panel   <- intersect(c("ACTB","GAPDH","UBC","RPL13A","TUBB"), common)

res <- list()
for (snm in names(src)) {
  for (f in c(0.05, 0.20)) {
    for (sd in c(47L, 1047L)) {
      sp <- add_spike(cnt, fib, src[[snm]]$idx, src[[snm]]$probs, f, sd)
      spiked_genes <- common[sort(unique(sp$spiked_idx))]
      spiked_panel <- intersect(spiked_genes, myel_panel)
      if (length(spiked_panel) < 2) spiked_panel <- intersect(spiked_genes, ker_panel)
      say("source=", snm, " frac=", f, " seed=", sd, " spiked_panel_n=", length(spiked_panel))
      for (tool in c("DecontX","SoupX")) {
        r <- switch(tool, DecontX = run_decontx(sp$m), SoupX = run_soupx(sp$m))
        delta <- pmax(r$est - base_est[[tool]], 0)
        em <- err_metrics(sp$truth[fib], delta[fib])
        if (is.null(em)) next
        out <- data.frame(source = snm, fraction = f, seed = sd, tool = tool,
                          em, runtime_s = r$sec,
                          spiked_panel_removal = 1 -
                            ps(r$cor, spiked_panel, fib) / max(ps(sp$m, spiked_panel, fib), 1),
                          keratin_retention = ps(r$cor, ker_panel, fib) /
                            max(ps(sp$m, ker_panel, fib), 1),
                          housekeeping_retention = ps(r$cor, hk_panel, fib) /
                            max(ps(sp$m, hk_panel, fib), 1),
                          myeloid_panel_retention = ps(r$cor, myel_panel, fib) /
                            max(ps(sp$m, myel_panel, fib), 1),
                          stringsAsFactors = FALSE)
        res[[length(res)+1]] <- out
        say("   ", tool, ": spiked_removal=", round(out$spiked_panel_removal,3),
            " keratin_ret=", round(out$keratin_retention,3),
            " RMSLE=", round(out$RMSLE,4), " (", round(r$sec,1),"s)")
      }
    }
  }
}
all <- rbindlist(res)
fwrite(all, file.path(ROOT, "05_report/tables/TableS111_crosscohort_soup_mismatch.csv"))
sm <- all[, .(n = .N,
              spiked_removal = round(mean(spiked_panel_removal),4),
              keratin_retention = round(mean(keratin_retention),4),
              housekeeping_retention = round(mean(housekeeping_retention),4),
              RMSLE = round(mean(RMSLE),4), CCC = round(mean(CCC),4)),
          by = .(source, fraction, tool)][order(source, fraction, tool)]
fwrite(sm, file.path(ROOT, "05_report/tables/TableS111b_crosscohort_mismatch_summary.csv"))
say("DONE rows=", nrow(all))
print(sm)
