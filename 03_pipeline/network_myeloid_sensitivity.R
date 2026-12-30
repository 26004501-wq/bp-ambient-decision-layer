# P3-C sensitivity: repeat the degree-matched neighbourhood test with the
# project's OWN immune annotation panel (the marker set used by the field
# pipeline's coarse annotation: PTPRC/CD3D/CD3E/LYZ/CD68/MS4A1) instead of the
# 20-gene myeloid set, so the result does not depend on a hand-picked set.
# Writes TableS106b (additive; TableS106 is left untouched).
suppressPackageStartupMessages({ library(data.table); library(igraph) })
set.seed(42)
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab  <- file.path(root, "05_report/tables")
ppi <- readRDS(file.path(root, "02_public_data/network_resources/omnipath_ppi.rds"))
setDT(ppi)
pp <- ppi[!is.na(source_genesymbol) & !is.na(target_genesymbol)]
pp <- pp[!grepl("^hsa-|^MIMAT", source_genesymbol) & !grepl("^hsa-|^MIMAT", target_genesymbol)]
pp <- pp[!grepl("_", source_genesymbol) & !grepl("_", target_genesymbol)]
g <- simplify(graph_from_data_frame(unique(pp[, .(source_genesymbol, target_genesymbol)]), directed = FALSE))
deg <- degree(g)
panel <- c("PTPRC", "CD3D", "CD3E", "LYZ", "CD68", "MS4A1")   # project annotation panel
panel_in <- intersect(panel, V(g)$name)
deg_bins <- function(d) cut(d, breaks = c(0, 2, 5, 10, 25, 50, 100, Inf),
                            include.lowest = TRUE, labels = FALSE)
test_genes <- intersect(c("LYZ", "S100A8", "S100A9", "CXCL9", "CXCL10", "CCL19",
                          "APOD", "TNFSF12"), V(g)$name)
rows <- list()
for (tg in test_genes) {
  nb <- neighbors(g, tg)$name
  obs <- if (length(nb)) mean(nb %in% panel_in) else NA_real_
  bin <- deg_bins(deg[[tg]]); cand <- setdiff(V(g)$name[deg_bins(deg) == bin], tg)
  nullv <- replicate(2000, { s <- sample(cand, 1); n2 <- neighbors(g, s)$name
                             if (!length(n2)) NA_real_ else mean(n2 %in% panel_in) })
  p <- (sum(nullv >= obs, na.rm = TRUE) + 1) / (sum(!is.na(nullv)) + 1)
  rows[[length(rows) + 1]] <- data.table(
    gene = tg, degree = deg[[tg]], n_neighbors = length(nb),
    observed_immune_frac = round(obs, 4),
    observed_immune_n = sum(nb %in% panel_in),
    null_mean_frac = round(mean(nullv, na.rm = TRUE), 5),
    fold_enrichment = if (mean(nullv, na.rm = TRUE) > 0) round(obs / mean(nullv, na.rm = TRUE), 2) else NA_real_,
    p_empirical = round(p, 4),
    marker_set = paste(panel_in, collapse = ";"),
    test = "first-neighbour fraction in the PROJECT immune annotation panel vs degree-matched random nodes (2000 perms)")
}
out <- rbindlist(rows, fill = TRUE)
out[, p_bh := round(p.adjust(p_empirical, "BH"), 4)]   # audit v3: multiplicity control
fwrite(out, file.path(tab, "TableS106b_immune_panel_sensitivity.csv"))
cat("[sens] rows:", nrow(out), "\n")
print(out[, .(gene, degree, observed_immune_n, observed_immune_frac, null_mean_frac, fold_enrichment, p_empirical)])
