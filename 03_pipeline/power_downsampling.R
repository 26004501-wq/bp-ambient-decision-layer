# P1 (top-journal path A-4): DIRECT power-downsampling demonstration.
#
# Gap addressed: the manuscript's central claim -- "significance retention
# tracks cohort power rather than cell type" -- was inferred indirectly
# (full-cohort retention + within-cohort permutation). This script makes the
# claim DIRECT: from the full-cohort skin pseudobulk (5 BP vs 8 HC), every
# feasible smaller draw is enumerated and DE stability recomputed on the SAME
# raw and DecontX-corrected matrices, exactly mirroring the discovery-subset
# design (4 BP + 3 HC skin).
#
# Design points (fibroblast AND keratinocyte, both matrices per draw):
#   (4 BP, 3 HC): C(5,4) x C(8,3) = 280 draws  (discovery-subset shape)
#   (5 BP, 3 HC): C(5,5) x C(8,3) =  56 draws
#   (4 BP, 8 HC): C(5,4) x C(8,8) =   5 draws
#   (5 BP, 8 HC):   full cohort  =   1 draw  (internal check: must reproduce
#                                 the raw-only retention 89.8% fib / 86.7% ker,
#                                 i.e. 724/806 and 2506/2889)
#   Draws below 4 per group are excluded, consistent with the >=4/group rule.
#
# Output: TableS79_power_downsampling.csv
#         (ct, n_bp, n_hc, draw_id, rho, retention, n_sig_raw)
# Validation: the (5,8) row is compared with TableS30 full-cohort metrics.

suppressPackageStartupMessages({
  library(DESeq2); library(data.table); library(Matrix); library(parallel)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab  <- file.path(root, "05_report/tables")
# supersede the intersection-era table (audit 2026-12-07)
old79 <- file.path(tab, "TableS79_power_downsampling.csv")
old79s <- file.path(tab, "TableS79_power_downsampling_summary.csv")
if (file.exists(old79) && !file.exists(file.path(tab, "TableS79_v20261207_intersection_previous.csv")))
  file.rename(old79, file.path(tab, "TableS79_v20261207_intersection_previous.csv"))
if (file.exists(old79s) && !file.exists(file.path(tab, "TableS79_power_downsampling_summary_v20261207_intersection_previous.csv")))
  file.rename(old79s, file.path(tab, "TableS79_power_downsampling_summary_v20261207_intersection_previous.csv"))
say <- function(...) cat("[pwrdemo]", format(Sys.time(), "%H:%M:%S"), ..., "\n")
say("start: loading pseudobulk matrices")
mats <- readRDS(file.path(root, "04_results/full_cohort/qc2/pseudobulk_matrices.rds"))
pb <- mats$pb; pb_dec <- mats$pb_dec; rm(mats); gc(FALSE)
qm <- fread(file.path(tab, "TableS27_cell_metadata_qc_full.csv"))
ctypes <- c("Fibroblast", "Keratinocyte")

pd_by_ct <- lapply(ctypes, function(ct) {
  d <- unique(qm[compartment == "skin" & celltype == ct,
                 .(sample_id, patient_id, group)])
  d <- d[group %in% c("BP", "HC")]
  d$key <- paste(d$sample_id, ct, sep = "|")
  d[order(d$group, d$sample_id)]
})
names(pd_by_ct) <- ctypes
for (ct in ctypes) say(ct, ": BP=", sum(pd_by_ct[[ct]]$group == "BP"),
                       " HC=", sum(pd_by_ct[[ct]]$group == "HC"))

de_one <- function(m, key, ct) {
  key_hc <- key[grepl("^HC", key)]; key_bp <- key[grepl("^BP", key)]
  cols <- c(key_hc, key_bp)                    # HC first, aligned with factor below
  mm <- as.matrix(m[, cols, drop = FALSE])
  mm <- mm[Matrix::rowSums(mm) >= 10, , drop = FALSE]
  dd <- data.frame(group = factor(c(rep("HC", length(key_hc)),
                                    rep("BP", length(key_bp))),
                                  levels = c("HC", "BP")))
  dds <- DESeqDataSetFromMatrix(round(mm), dd, design = ~ group)
  dds <- suppressWarnings(suppressMessages(DESeq(dds, quiet = TRUE)))
  rr <- suppressMessages(results(dds, contrast = c("group", "BP", "HC")))
  data.frame(gene = rownames(rr), lfc = as.numeric(rr$log2FoldChange),
             padj = as.numeric(rr$padj))
}
stability_for <- function(key, ct) {
  a <- de_one(pb, key, ct); b <- de_one(pb_dec, key, ct)
  z <- merge(a[, c("gene", "lfc", "padj")], b[, c("gene", "lfc")],
             by = "gene", suffixes = c("_raw", "_dec"))
  rho <- cor(z$lfc_raw, z$lfc_dec, method = "spearman", use = "complete.obs")
  sig <- a[!is.na(a$padj) & a$padj < 0.05, ]              # raw-only denominator
  bmap <- setNames(b$padj, b$gene)
  pdec <- bmap[sig$gene]                                   # absent -> not retained
  ret <- mean(!is.na(pdec) & pdec < 0.05)
  c(rho = rho, retention = ret, n_sig = nrow(sig))
}

## enumerate draws ------------------------------------------------------------
## (4,3): C(5,4) x C(8,3) = 280; (5,3): 1 x 56 = 56; (4,8): 5 x 1 = 5; (5,8): 1
draws <- list()
di <- 0L
for (ct in ctypes) {
  pd <- pd_by_ct[[ct]]
  bp <- pd$sample_id[pd$group == "BP"]; hc <- pd$sample_id[pd$group == "HC"]
  for (nb in c(4, 5)) for (nh in c(3, 8)) {
    if (nb > length(bp) || nh > length(hc)) next
    bp_cmb <- combn(bp, nb, simplify = FALSE)
    hc_cmb <- combn(hc, nh, simplify = FALSE)
    for (b in bp_cmb) for (h in hc_cmb) {
      di <- di + 1L
      draws[[di]] <- list(ct = ct, n_bp = nb, n_hc = nh, draw_id = di,
                          bp = b, hc = h)
    }
  }
}
say("total draws:", length(draws))

cl <- makeCluster(4L)
invisible(clusterEvalQ(cl, suppressPackageStartupMessages({
  library(DESeq2); library(Matrix)
})))
clusterExport(cl, c("pb", "pb_dec", "pd_by_ct", "de_one", "stability_for"))
run_draw <- function(d) {
  pd <- pd_by_ct[[d$ct]]
  key <- paste(c(d$bp, d$hc), d$ct, sep = "|")
  r <- stability_for(key, d$ct)
  data.frame(ct = d$ct, n_bp = d$n_bp, n_hc = d$n_hc, draw_id = d$draw_id,
             rho = unname(r["rho"]), retention = unname(r["retention"]),
             n_sig_raw = as.integer(unname(r["n_sig"])))
}
say("running", length(draws), "draws on 4 workers (each draw = 2 DESeq2 runs)")
res <- clusterApplyLB(cl, draws, run_draw)
stopCluster(cl)
out <- rbindlist(res)
fwrite(out, file.path(tab, "TableS79_power_downsampling.csv"))
say("done; rows=", nrow(out))

## summary + internal validation ----------------------------------------------
sm <- out[, .(n_draws = .N, mean_retention = mean(retention, na.rm = TRUE),
              min_retention = min(retention, na.rm = TRUE),
              max_retention = max(retention, na.rm = TRUE),
              median_n_sig = as.numeric(median(n_sig_raw))),
          by = .(ct, n_bp, n_hc)]
fwrite(sm, file.path(tab, "TableS79_power_downsampling_summary.csv"))
say("summary:")
print(sm)
# internal check against the published full-cohort numbers
chk <- out[ct == "Fibroblast" & n_bp == 5 & n_hc == 8]
say("VALIDATION fib (5,8): retention=", round(chk$retention, 4),
    " n_sig=", chk$n_sig_raw, " (raw-only convention: 89.8%, 806)")
chk2 <- out[ct == "Keratinocyte" & n_bp == 5 & n_hc == 8]
say("VALIDATION ker (5,8): retention=", round(chk2$retention, 4),
    " n_sig=", chk2$n_sig_raw, " (raw-only convention: 86.7%, 2889)")
