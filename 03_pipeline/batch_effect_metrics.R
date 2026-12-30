# Reviewer round: batch-effect quantification (previously only Harmony
# correction without any validation metric).
# (a) Cell level: kNN label-mixing (LISI-style) on the integrated embedding,
#     subsampled for tractability, for both cohorts.
#     Metric: mean fraction of same-comp_group among 30 nearest neighbours
#     (lower = better mixing across groups) + per-sample LISI-1 analogue.
# (b) Pseudobulk level: PCA on log-CPM pseudobulk profiles, then a hand-rolled
#     PERMANOVA (Euclidean on top PCs, 999 permutations) testing group vs
#     sample/part structure, so we can state how much variance separates
#     biological groups from technical sample structure.
# Outputs: TableS51_batch_effect_metrics.csv (+ console PCA variance shares)
suppressPackageStartupMessages({library(Seurat); library(data.table); library(Matrix); library(RANN)})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab <- file.path(root, "05_report/tables")
say <- function(..., sep = " ") cat("[batch]", format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = sep)
set.seed(42)
K <- 30L
PERMS <- 999L

## ---- (a) cell-level kNN mixing ---------------------------------------------
lisi_mix <- function(o, labels, n_sub = 12000) {
  emb <- Embeddings(o, "umap")
  idx <- sample(seq_len(nrow(emb)), min(n_sub, nrow(emb)))
  e <- emb[idx, ]
  lb <- labels[idx]
  nn <- RANN::nn2(e, e, k = K + 1)$nn.idx[, -1, drop = FALSE]
  same <- rowMeans(matrix(lb[nn], nrow = length(idx), ncol = K) == lb)
  # LISI-1 analogue: expected number of distinct labels among K neighbours
  out <- data.frame(
    label_level = "comp_group",
    n_cells = length(idx),
    mean_same_label_fraction = mean(same),
    median = median(same))
  # per-sample version (stricter: within-compartment sample mixing)
  lbl2 <- as.character(o$sample_id)[idx]
  nn2 <- RANN::nn2(e, e, k = K + 1)$nn.idx[, -1, drop = FALSE]
  same2 <- rowMeans(matrix(lbl2[nn2], nrow = length(idx), ncol = K) == lbl2)
  # expected distinct samples among neighbours (inverse Simpson on 30 neighbours)
  exp_distinct <- numeric(length(idx))
  for (i in seq_len(length(idx))) {
    tb <- table(lbl2[nn2[i, ]])
    p <- tb / sum(tb)
    exp_distinct[i] <- 1 / sum(p^2)
  }
  rbind(out,
        data.frame(label_level = "sample_id", n_cells = length(idx),
                   mean_same_label_fraction = mean(same2), median = median(same2)),
        data.frame(label_level = "distinct_samples_in_30NN (inverse Simpson)",
                   n_cells = length(idx),
                   mean_same_label_fraction = mean(exp_distinct), median = median(exp_distinct)))
}

say("full cohort: loading + kNN mixing")
o <- readRDS(file.path(root, "04_results/full_cohort/results/seurat_final.rds"))
cg_full <- paste(o$group, o$compartment, sep = "-")
res_full <- lisi_mix(o, cg_full)
res_full$cohort <- "full_33_Harmony"
rm(o); gc(FALSE)

say("discovery subset: loading + kNN mixing")
o2 <- readRDS(file.path(root, "04_results/public_pilot/results/seurat_final_qc2.rds"))
o2$comp_group <- paste(o2$group, o2$compartment, sep = "-")
res_pilot <- lisi_mix(o2, as.character(o2$comp_group))
res_pilot$cohort <- "pilot_13_Harmony"
rm(o2); gc(FALSE)

## ---- (b) pseudobulk-level PERMANOVA ----------------------------------------
mats <- readRDS(file.path(root, "04_results/full_cohort/qc2/pseudobulk_matrices.rds"))
pb <- mats$pb
pd0 <- fread(file.path(tab, "TableS27_cell_metadata_qc_full.csv"))
keys <- colnames(pb)
sam <- sub("\\|.*$", "", keys)
cts <- sub("^.*\\|", "", keys)
pd_map <- unique(pd0[, .(sample_id, group, compartment)])
gr <- pd_map$group[match(sam, pd_map$sample_id)]
comp <- pd_map$compartment[match(sam, pd_map$sample_id)]

# log-CPM pseudobulk, keep variable genes
lcpm <- log1p(t(t(pb) / Matrix::colSums(pb)) * 1e5)
v <- matrixStats::rowVars(as.matrix(lcpm))
lcpm <- lcpm[order(v, decreasing = TRUE)[seq_len(min(5000, nrow(lcpm)))], , drop = FALSE]
pc <- prcomp(as.matrix(t(lcpm)), scale. = FALSE, center = TRUE)
npc <- 10L
X <- pc$x[, seq_len(npc), drop = FALSE]
say("pseudobulk PCA: PC1-10 explain",
    round(sum(pc$sdev[seq_len(npc)]^2) / sum(pc$sdev^2) * 100, 1), "% of variance", sep = " ")

perm_permanova <- function(Y, grouping, perms) {
  D <- as.matrix(dist(Y))
  n <- nrow(D)
  f_stat <- function(D, g) {
    centr <- sapply(unique(g), function(l) colMeans(D[g == l, g == l, drop = FALSE]))
    # pseudo-F via within/between sums on squared distances
    ss_within <- 0
    for (l in unique(g)) {
      sub <- D[g == l, g == l, drop = FALSE]
      ss_within <- ss_within + sum(sub^2) / (2 * sum(g == l))
    }
    ss_total <- sum(D^2) / (2 * n)
    ss_between <- ss_total - ss_within
    k <- length(unique(g))
    a <- k - 1
    b <- n - k
    (ss_between / a) / (ss_within / b)
  }
  f0 <- f_stat(D, grouping)
  pv <- 1
  for (p in seq_len(perms)) {
    if (f_stat(D, sample(grouping)) >= f0) pv <- pv + 1
  }
  c(F = f0, p = pv / (perms + 1))
}

p_group  <- perm_permanova(X, gr, PERMS)
p_comp   <- perm_permanova(X, comp, PERMS)
p_sample <- perm_permanova(X, sam, PERMS)

perm_tab <- data.frame(
  contrast = c("group (BP vs HC)", "compartment (skin/pbmc/blister)", "sample (33 levels)"),
  pseudo_F = round(c(p_group[["F"]], p_comp[["F"]], p_sample[["F"]]), 2),
  permutations = PERMS,
  p_value = c(p_group[["p"]], p_comp[["p"]], p_sample[["p"]]),
  note = "PERMANOVA on top-10 PCs of log-CPM pseudobulk (5000 most variable genes), Euclidean")
fwrite(perm_tab, file.path(tab, "TableS53_permanova_pseudobulk.csv"))

final <- rbind(res_full, res_pilot)
fwrite(final, file.path(tab, "TableS51_batch_effect_metrics.csv"))
say("batch metrics written:\n", paste(capture.output(print(final)), collapse = "\n"), sep = "")
say("PERMANOVA:\n", paste(capture.output(print(perm_tab)), collapse = "\n"), sep = "")
say("DONE")
