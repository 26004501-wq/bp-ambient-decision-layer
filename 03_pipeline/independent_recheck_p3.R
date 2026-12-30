# Independent recheck of the P3 network-layer headline numbers.
#
# Deliberately does NOT read TableS101/S102/S104/S105/S106 (the delivered
# summary tables). Everything is recomputed from primary inputs:
#   * activity consensus  <- TableS100 per-source scores + BH padj
#   * algorithm Spearman  <- TableS100 scores
#   * intercell facts     <- 02_public_data/network_resources/intercell_lr.rds
#   * PPI degree/myeloid  <- 02_public_data/network_resources/omnipath_ppi.rds
# Run after any change to the network layer; it prints the numbers the
# manuscripts quote so they can be compared line by line.

suppressPackageStartupMessages({ library(data.table); library(igraph) })
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab  <- file.path(root, "05_report/tables")
netd <- file.path(root, "02_public_data/network_resources")
act <- fread(file.path(tab, "TableS100_network_activity_differential.csv"))

## (1) activity-level CCS consensus, recomputed from scores ------------------
# Corrected 2026-12-17 (audit v4 M3): consensus only over raw-significant
# units; expected DoRothEA 112/43/10 and PROGENy 27/3/3 (not the withdrawn
# 99/36/73 & 25/3/8, which folded step-0 units into "erased").
sig <- act[!is.na(padj) & padj < 0.05]
w <- dcast(sig, disease + lineage + resource + method + source ~ corrector,
           value.var = "source", fun.aggregate = length)
for (cc in c("raw", "DecontX", "SoupX")) if (!cc %in% names(w)) w[, (cc) := 0L]
w[, verdict := fifelse(raw == 0, "step0",
                fifelse(DecontX > 0 & SoupX > 0, "robust",
                fifelse(DecontX > 0 | SoupX > 0, "tool-specific", "erased")))]
cons <- w[, .(consensus = fifelse(sum(verdict == "robust") >= 0.5 * .N, "robust",
              fifelse(sum(verdict %in% c("robust", "tool-specific")) >= 0.5 * .N,
                      "tool-dependent", "erased"))),
          by = .(disease, lineage, resource, source)]
# FIX(2026-12-17, audit v4 M3): the consensus must be computed ONLY over units
# that reached raw significance, exactly as network_activity.R now does.
# Previously step-0 units (raw == 0 but corrected-significant) were pooled in
# and fell through to "erased", producing the withdrawn 99/36/73 & 25/3/8.
w <- w[raw > 0]
cons <- w[, .(consensus = fifelse(sum(verdict == "robust") >= 0.5 * .N, "robust",
              fifelse(sum(verdict %in% c("robust", "tool-specific")) >= 0.5 * .N,
                      "tool-dependent", "erased"))),
          by = .(disease, lineage, resource, source)]
stopifnot(cons[, .N] == 198L)  # 165 DoRothEA + 33 PROGENy raw-significant units
cat("== independent activity consensus (raw-significant units only; manuscript: DoRothEA 112/43/10, PROGENy 27/3/3) ==\n")
print(cons[, .N, by = .(resource, consensus)][order(resource, -N)])

## (2) algorithm concordance from scores -------------------------------------
cat("\n== independent median Spearman per resource ==\n")
for (rs in c("PROGENy", "DoRothEA")) {
  sub <- act[resource == rs]
  keys <- unique(sub[, .(disease, lineage, corrector)])
  rhos <- c()
  for (ki in seq_len(nrow(keys))) {
    s2 <- sub[disease == keys$disease[ki] & lineage == keys$lineage[ki] &
              corrector == keys$corrector[ki]]
    ww <- dcast(s2, source ~ method, value.var = "score")
    ms <- setdiff(names(ww), "source")
    for (i in seq_len(length(ms) - 1)) for (j in (i + 1):length(ms)) {
      ok <- complete.cases(ww[[ms[i]]], ww[[ms[j]]])
      if (sum(ok) < 10) next
      rhos <- c(rhos, suppressWarnings(cor(ww[[ms[i]]][ok], ww[[ms[j]]][ok], method = "spearman")))
    }
  }
  cat(sprintf("  %-9s median=%.3f  min=%.3f  pairs=%d\n", rs, median(rhos), min(rhos), length(rhos)))
}

## (3) intercellular facts straight from the resource ------------------------
ic <- as.data.table(readRDS(file.path(netd, "intercell_lr.rds")))
lr <- ic[!grepl("_", source_genesymbol) & !grepl("_", target_genesymbol)]
cat("\n== independent intercell facts ==\n")
for (g in c("LYZ", "TNFSF12", "TNFRSF12A", "CXCL9", "CCL19")) {
  n <- nrow(lr[source_genesymbol == g | target_genesymbol == g])
  sec <- any(lr[source_genesymbol == g]$secreted_intercell_source, na.rm = TRUE)
  cat(sprintf("  %-10s edges=%-5d secreted_as_source=%s\n", g, n, sec))
}

## (4) PPI degree and myeloid neighbours from the raw interaction set --------
ppi <- as.data.table(readRDS(file.path(netd, "omnipath_ppi.rds")))
pp <- ppi[!is.na(source_genesymbol) & !is.na(target_genesymbol)]
pp <- pp[!grepl("^hsa-|^MIMAT", source_genesymbol) & !grepl("^hsa-|^MIMAT", target_genesymbol)]
pp <- pp[!grepl("_", source_genesymbol) & !grepl("_", target_genesymbol)]
g <- simplify(graph_from_data_frame(unique(pp[, .(source_genesymbol, target_genesymbol)]),
                                    directed = FALSE))
myeloid <- c("LYZ", "S100A8", "S100A9", "CD14", "CD68", "ITGAM", "FCGR3A", "CSF1R", "AIF1",
             "TYROBP", "LST1", "FCN1", "VCAN", "MNDA", "CFP", "CTSS", "CYBA", "NCF2",
             "CD163", "MS4A7")
cat("\n== independent PPI facts ==\n")
for (tg in c("S100A8", "S100A9", "TNFSF12", "LYZ")) {
  nb <- neighbors(g, tg)$name
  cat(sprintf("  %-8s degree=%-4d myeloid_neighbors=%d\n", tg, length(nb), sum(nb %in% myeloid)))
}
cat(sprintf("  graph: %d nodes / %d edges\n", vcount(g), ecount(g)))
cat("\nDONE\n")
