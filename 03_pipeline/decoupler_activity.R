# P0-extension: pathway/TF activity stability benchmark (decoupleR).
# Framework mirrors the gene-level DE stability analysis but at the
# functional level: for each skin cell type, infer MSigDB Hallmark pathway and
# C3 TF-target activities on raw vs DecontX-corrected pseudobulk profiles,
# then quantify (i) effect-size concordance (Spearman rho of activity
# effects across pathways/TFs), (ii) top-quartile retention, and
# (iii) top-10 overlap.
# Outputs: TableS55_activity_stability_hallmark.csv,
#          TableS56_activity_stability_c3_tft.csv
suppressPackageStartupMessages({
  library(decoupleR); library(data.table); library(Matrix)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab <- file.path(root, "05_report/tables")
say <- function(..., sep = " ") cat("[decol]", format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = sep)

mats <- readRDS(file.path(root, "04_results/full_cohort/qc2/pseudobulk_matrices.rds"))
pb <- mats$pb; pb_dec <- mats$pb_dec; rm(mats); gc(FALSE)
qm <- fread(file.path(root, "05_report/tables/TableS27_cell_metadata_qc_full.csv"))
pd_map <- unique(qm[compartment == "skin", .(sample_id, group)])
say("pseudobulk loaded: ", ncol(pb), " columns", sep = "")

# log1p-CPM transform (decoupleR MLM expects roughly linear log-scale input)
# restricted to skin BP/HC samples (pd_map comes from TableS27, skin only)
prep <- function(m, ct, pd_map) {
  cols <- grep(paste0("\\|", ct, "$"), colnames(m), value = TRUE)
  sam <- sub("\\|.*$", "", cols)
  keep <- sam %in% pd_map$sample_id
  sub <- m[, cols[keep], drop = FALSE]
  l <- log1p(t(t(sub) / Matrix::colSums(sub)) * 1e5)
  l
}

# Prior-knowledge networks: MSigDB Hallmark (pathways) and C3:TFT (TF target
# sets) via msigdbr — a fully local, versioned resource chosen after the
# OmnipathR download (PROGENy/DoRothEA) proved network-unreachable in this
# environment. Unweighted sets are run through decoupleR ULM.
suppressPackageStartupMessages(library(msigdbr))
hall <- msigdbr(species = "human", collection = "H")
net_hallmark <- data.frame(.source = hall$gs_name, .target = hall$gene_symbol,
                          .mor = 1, .likelihood = 1, stringsAsFactors = FALSE)
c3 <- msigdbr(species = "human", collection = "C3")
net_c3tft <- data.frame(.source = c3$gs_name, .target = c3$gene_symbol,
                           .mor = 1, .likelihood = 1, stringsAsFactors = FALSE)
say("networks: hallmark ", nrow(net_hallmark), " rows / ", length(unique(net_hallmark$.source)),
    " pathways; C3 ", nrow(net_c3tft), " rows / ", length(unique(net_c3tft$.source)),
    " TF sets", sep = "")

stability_block <- function(act_raw, act_dec, pd) {
  # act matrices: pathway/TF x sample (ordered as pd)
  grp <- factor(pd$group, levels = c("HC", "BP"))
  eff_raw <- rowMeans(act_raw[, grp == "BP", drop = FALSE]) - rowMeans(act_raw[, grp == "HC", drop = FALSE])
  eff_dec <- rowMeans(act_dec[, grp == "BP", drop = FALSE]) - rowMeans(act_dec[, grp == "HC", drop = FALSE])
  rho <- cor(eff_raw, eff_dec, method = "spearman", use = "complete.obs")
  # top-quartile retention by |effect|
  n_top <- max(2L, floor(length(eff_raw) / 4))
  top_raw <- head(order(abs(eff_raw), decreasing = TRUE), n_top)
  top_dec <- head(order(abs(eff_dec), decreasing = TRUE), n_top)
  ret <- mean(top_raw %in% top_dec)
  top10_raw <- head(order(abs(eff_raw), decreasing = TRUE), 10)
  top10_dec <- head(order(abs(eff_dec), decreasing = TRUE), 10)
  j10 <- length(intersect(top10_raw, top10_dec)) / length(union(top10_raw, top10_dec))
  data.frame(
    n_features = length(eff_raw), spearman_rho = round(rho, 4),
    top_quartile_retention = round(ret, 4), top10_jaccard = round(j10, 4),
    strongest_raw = paste(rownames(act_raw)[head(order(abs(eff_raw), decreasing = TRUE), 5)], collapse = "; "),
    strongest_corrected = paste(rownames(act_raw)[head(order(abs(eff_dec), decreasing = TRUE), 5)], collapse = "; "))
}

run_acts <- function(mat, net) {
  net <- net[!duplicated(net[c(".source", ".target")]), , drop = FALSE]
  # W_SUM: no per-gene regression, so no collinearity limit on the number of
  # sources per sample count (MLM failed on the 7-sample fibroblast arm with
  # 3,714 TF sets)
  run_wsum(mat = as.matrix(mat), network = as.data.frame(net),
           .source = ".source", .target = ".target")
}

rows <- list()
for (ct in c("Keratinocyte", "Fibroblast")) {
  m_raw <- prep(pb, ct, pd_map); m_dec <- prep(pb_dec, ct, pd_map)
  common <- intersect(rownames(m_raw), rownames(m_dec))
  m_raw <- m_raw[common, , drop = FALSE]; m_dec <- m_dec[common, , drop = FALSE]
  sam <- sub("\\|.*$", "", colnames(m_raw))
  pd <- pd_map[match(sam, pd_map$sample_id), ]
  for (nm in c("hallmark", "c3_tft")) {
    net <- if (nm == "hallmark") net_hallmark else net_c3tft
    a_raw <- run_acts(m_raw, net)
    a_dec <- run_acts(m_dec, net)
    # keep one row per (condition, source): wsum returns several statistics
    a_raw <- a_raw[a_raw$statistic == "wsum", , drop = FALSE]
    a_dec <- a_dec[a_dec$statistic == "wsum", , drop = FALSE]
    shared <- intersect(a_raw$condition, a_dec$condition)
    a_raw <- a_raw[a_raw$condition %in% shared, ]
    a_dec <- a_dec[a_dec$condition %in% shared, ]
    # reshape: source (pathway/TF) as ROWS = features, condition (sample) as columns.
    # data.table has no formal rownames, so t() on it loses the condition labels;
    # convert to data.frame with explicit rownames first.
    to_mat <- function(a) {
      d0 <- as.data.frame(data.table::dcast(data.table::setDT(a), condition ~ source, value.var = "score"))
      rownames(d0) <- d0$condition
      t(as.matrix(d0[, -1, drop = FALSE]))
    }
    r_mat <- to_mat(a_raw)
    d_mat <- to_mat(a_dec)
    # strip the "|<celltype>" suffix so column names match pd_map$sample_id
    colnames(r_mat) <- sub("\\|.*$", "", colnames(r_mat))
    colnames(d_mat) <- sub("\\|.*$", "", colnames(d_mat))
    # align: columns = samples (order follows pd), rows = pathways/TFs (common set)
    shared_s <- intersect(colnames(r_mat), colnames(d_mat))
    r_mat <- r_mat[, shared_s, drop = FALSE]
    d_mat <- d_mat[, shared_s, drop = FALSE]
    common_f <- intersect(rownames(r_mat), rownames(d_mat))
    r_m <- r_mat[common_f, pd$sample_id, drop = FALSE]
    d_m <- d_mat[common_f, pd$sample_id, drop = FALSE]
    blk <- stability_block(r_m, d_m, pd)
    blk <- cbind(data.frame(assay = nm, celltype = ct), blk)
    rows[[length(rows) + 1]] <- blk
    say(ct, "/", nm, ": rho=", blk$spearman_rho, " topQ retention=", blk$top_quartile_retention,
        " top10 J=", blk$top10_jaccard, sep = "")
  }
}
out <- do.call(rbind, rows)
fwrite(out, file.path(tab, "TableS55_activity_stability_hallmark.csv"))
fwrite(out[out$assay == "c3_tft", ], file.path(tab, "TableS56_activity_stability_c3_tft.csv"))
say("DONE")
