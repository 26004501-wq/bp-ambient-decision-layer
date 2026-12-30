# P3-B + P3-C: ligand-receptor evidence and PPI / myeloid-neighbourhood tests
# for the 58 gated claims, using the OmniPath resources fetched 2026-12-17.
#
# P3-B (TableS104): for every gene-level claim, what does the intercellular
#   communication database say the gene IS (ligand / receptor / adhesion / ecm /
#   secreted), who are its annotated partners, and -- for the BP cohort, the
#   only arm with a full cell-type expression object cached -- is the cognate
#   partner expressed in a compartment other than the claimed one?
# P3-C (TableS105/S106): PPI degree / neighbourhood of each claim gene, and a
#   degree-matched permutation test asking whether the first neighbours of the
#   misassigned myeloid markers (LYZ, S100A8, S100A9) are enriched for myeloid
#   genes -- network evidence for the "myeloid marker in barrier cells" call.
#
# Seed 42. Nothing here modifies the gene-level verdict tables.

suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(igraph); library(Seurat)
})
set.seed(42)
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab  <- file.path(root, "05_report/tables")
netd <- file.path(root, "02_public_data/network_resources")
say  <- function(...) cat("[netlr]", format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = " ")

## ---- claims ----------------------------------------------------------------
s85 <- fread(file.path(tab, "TableS85_field_reanalysis_gene_verdicts.csv"))
is_gene <- function(x) grepl("^[A-Za-z0-9][A-Za-z0-9-]*$", x) &
  !grepl("set|genes|panel|MHC|ISG|chemokine", x, ignore.case = TRUE)
claims <- s85[is_gene(claimed_gene)]
say("gene-level claims:", nrow(claims), "of", nrow(s85))

## ---- resources -------------------------------------------------------------
ic  <- readRDS(file.path(netd, "intercell_lr.rds"))
ppi <- readRDS(file.path(netd, "omnipath_ppi.rds"))
setDT(ic); setDT(ppi)
ic[, `:=`(src = source_genesymbol, tgt = target_genesymbol)]
ic <- ic[!is.na(src) & !is.na(tgt)]
lr <- ic[!grepl("_", src) & !grepl("_", tgt)]          # single-gene endpoints only
say("intercell edges (single-gene endpoints):", nrow(lr),
    "| unique genes:", uniqueN(c(lr$src, lr$tgt)))

## ---- P3-B: per-claim LR evidence ------------------------------------------
roles_of <- function(g) {
  a <- unique(lr[src == g]$category_intercell_source)
  b <- unique(lr[tgt == g]$category_intercell_target)
  list(src = paste(sort(a), collapse = ";"), tgt = paste(sort(b), collapse = ";"))
}
partners_of <- function(g) {
  p1 <- lr[src == g, .(partner = tgt, partner_category = category_intercell_target,
                       n_refs = n_references)]
  p2 <- lr[tgt == g, .(partner = src, partner_category = category_intercell_source,
                       n_refs = n_references)]
  rbind(p1, p2)[, .(n_refs = max(n_refs), partner_category = partner_category[1]),
                by = partner][order(-n_refs)]
}

## BP cohort expression (the only arm with a cached cell-type object)
seu <- readRDS(file.path(root, "04_results/full_cohort/results/seurat_final.rds"))
ct <- seu@meta.data$celltype
dat <- GetAssayData(seu, assay = "RNA", layer = "data")
cts <- sort(unique(ct))
B <- Matrix::sparseMatrix(i = seq_along(ct), j = match(ct, cts), x = 1,
                          dims = c(length(ct), length(cts)))
cell_means <- function(genes) {
  g <- intersect(genes, rownames(dat))
  if (!length(g)) return(NULL)
  m <- as.matrix(dat[g, , drop = FALSE] %*% B)
  # FIX(2026-12-17, audit v3 blocker): dividing a matrix by a length-ncol vector
  # recycles column-major over the WHOLE matrix, so `m / colSums(B)` silently
  # mis-aligned divisors whenever nrow(m) != ncol(B) (LYZ came out 13.88 instead
  # of 3.43, above the data-layer maximum). Use sweep() for an explicit
  # column-wise division, and assert the arithmetic invariant below.
  out <- sweep(m, 2, Matrix::colSums(B), "/")
  colnames(out) <- cts
  stopifnot(max(out) <= max(dat@x) + 1e-8)   # a mean can never exceed the data max
  out
}
say("BP expression object:", nrow(dat), "genes x", ncol(dat), "cells;", length(cts), "cell types")

rows <- list()
for (i in seq_len(nrow(claims))) {
  g <- claims$claimed_gene[i]
  r <- roles_of(g)
  pt <- partners_of(g)
  mm <- cell_means(c(g, if (nrow(pt)) pt$partner[seq_len(min(15, nrow(pt)))] else character()))
  gmax <- if (!is.null(mm) && g %in% rownames(mm)) {
    v <- mm[g, ]; c(celltype = names(which.max(v)), mean = round(max(v), 3))
  } else c(celltype = NA_character_, mean = NA_real_)
  pmax <- c(celltype = NA_character_, mean = NA_real_)
  if (!is.null(mm) && nrow(pt)) {
    pg <- intersect(pt$partner, rownames(mm))
    if (length(pg)) {
      v <- colMeans(mm[pg, , drop = FALSE])
      pmax <- c(celltype = names(which.max(v)), mean = round(max(v), 3))
    }
  }
  rows[[length(rows) + 1]] <- data.table(
    claim_id = claims$claim_id[i], gene = g, source = claims$source[i],
    our_celltype = claims$our_celltype[i], gate_class = claims$gate_class[i],
    roles_as_source = r$src, roles_as_target = r$tgt,
    # FIX(2026-12-17, audit v3): any(logical(0)) is FALSE, so a gene with NO
    # intercell edges was reported as "not secreted" -- an absence-of-annotation
    # artifact (lysozyme is a well-known secreted protein). Three states now.
    secreted = if (nrow(lr[src == g]) == 0) "no_annotation"
               else if (any(lr[src == g]$secreted_intercell_source, na.rm = TRUE)) "TRUE"
               else "FALSE",
    n_partners = nrow(pt),
    top_partners = if (nrow(pt)) paste(head(pt$partner, 8), collapse = ";") else "",
    top_partner_categories = if (nrow(pt)) paste(head(pt$partner_category, 8), collapse = ";") else "",
    bp_gene_max_celltype = gmax[["celltype"]], bp_gene_max_mean = gmax[["mean"]],
    bp_partner_max_celltype = pmax[["celltype"]], bp_partner_max_mean = pmax[["mean"]],
    evidence_scope = "OmniPath intercell (all claims) + BP-cohort expression (BP only)")
}
lr_dt <- rbindlist(rows, fill = TRUE)
fwrite(lr_dt, file.path(tab, "TableS104_claim_lr_evidence.csv"))
say("TableS104 rows:", nrow(lr_dt), "| claims with >=1 partner:", sum(lr_dt$n_partners > 0))

## ---- P3-C: PPI graph -------------------------------------------------------
pp <- ppi[!is.na(source_genesymbol) & !is.na(target_genesymbol)]
pp <- pp[!grepl("^hsa-|^MIMAT", source_genesymbol) & !grepl("^hsa-|^MIMAT", target_genesymbol)]
pp <- pp[!grepl("_", source_genesymbol) & !grepl("_", target_genesymbol)]
edges <- unique(pp[, .(source_genesymbol, target_genesymbol)])
g <- graph_from_data_frame(edges, directed = FALSE)
g <- simplify(g)
say("PPI graph:", vcount(g), "nodes |", ecount(g), "edges")

deg <- degree(g)
claim_genes <- unique(claims$claimed_gene)
in_net <- intersect(claim_genes, V(g)$name)
say("claim genes in PPI:", length(in_net), "of", length(claim_genes))

myeloid <- c("LYZ","S100A8","S100A9","CD14","CD68","ITGAM","FCGR3A","CSF1R","AIF1",
             "TYROBP","LST1","FCN1","VCAN","MNDA","CFP","CTSS","CYBA","NCF2","CD163","MS4A7")
myeloid_in <- intersect(myeloid, V(g)$name)

nb_frac <- function(node, set) {
  nb <- neighbors(g, node)$name
  if (!length(nb)) return(c(n = 0L, frac = NA_real_))
  c(n = length(nb), frac = mean(nb %in% set))
}
deg_bins <- function(d) cut(d, breaks = c(0, 2, 5, 10, 25, 50, 100, Inf),
                            include.lowest = TRUE, labels = FALSE)

# degree-matched null for the myeloid-neighbourhood test
null_frac <- function(node, set, n_perm = 2000) {
  d <- deg[[node]]; bin <- deg_bins(d)
  cand <- V(g)$name[deg_bins(deg) == bin]
  cand <- setdiff(cand, node)
  replicate(n_perm, {
    s <- sample(cand, 1)
    nb <- neighbors(g, s)$name
    if (!length(nb)) NA_real_ else mean(nb %in% set)
  })
}

test_genes <- c("LYZ", "S100A8", "S100A9", "CXCL9", "CXCL10", "CCL19", "APOD", "TNFSF12")
test_genes <- intersect(test_genes, V(g)$name)
enr <- list()
for (tg in test_genes) {
  obs <- nb_frac(tg, myeloid_in)
  nullv <- null_frac(tg, myeloid_in)
  p <- (sum(nullv >= obs[["frac"]], na.rm = TRUE) + 1) / (sum(!is.na(nullv)) + 1)
  null_mean <- mean(nullv, na.rm = TRUE)
  enr[[length(enr) + 1]] <- data.table(
    gene = tg, degree = deg[[tg]], n_neighbors = obs[["n"]],
    observed_myeloid_frac = round(obs[["frac"]], 4),
    observed_myeloid_n = sum(neighbors(g, tg)$name %in% myeloid_in),
    null_mean_frac = round(null_mean, 5),
    null_p95_frac = round(quantile(nullv, 0.95, na.rm = TRUE), 5),
    fold_enrichment = if (null_mean > 0) round(obs[["frac"]] / null_mean, 2) else NA_real_,
    p_empirical = round(p, 4),
    interpretation = fifelse(obs[["frac"]] == 0, "no myeloid neighbour at all -- PPI neighbourhood carries no cell-of-origin signal for this gene",
                     fifelse(p < 0.05, "enriched vs degree-matched null", "not distinguishable from degree-matched null")),
    test = "first-neighbour fraction in myeloid marker set vs degree-matched random nodes (2000 perms)")
}
enr_dt <- rbindlist(enr, fill = TRUE)
# audit v3 major: 8 tests were reported without multiplicity control
enr_dt[, p_bh := round(p.adjust(p_empirical, "BH"), 4)]
fwrite(enr_dt, file.path(tab, "TableS106_myeloid_neighborhood_enrichment.csv"))
say("TableS106 rows:", nrow(enr_dt))
print(enr_dt[, .(gene, degree, observed_myeloid_n, observed_myeloid_frac,
                 null_mean_frac, fold_enrichment, p_empirical)])

ppi_rows <- list()
for (cg in claim_genes) {
  if (cg %in% V(g)$name) {
    nb <- neighbors(g, cg)$name
    nf <- nb_frac(cg, myeloid_in)
    ppi_rows[[length(ppi_rows) + 1]] <- data.table(
      gene = cg, in_ppi = TRUE, degree = deg[[cg]], n_neighbors = nf[["n"]],
      myeloid_neighbor_frac = round(nf[["frac"]], 4),
      top_neighbors = paste(head(nb[order(-deg[nb])], 10), collapse = ";"))
  } else {
    ppi_rows[[length(ppi_rows) + 1]] <- data.table(
      gene = cg, in_ppi = FALSE, degree = NA_integer_, n_neighbors = NA_integer_,
      myeloid_neighbor_frac = NA_real_, top_neighbors = "")
  }
}
ppi_dt <- rbindlist(ppi_rows, fill = TRUE)
fwrite(ppi_dt, file.path(tab, "TableS105_claim_ppi_stats.csv"))
say("TableS105 rows:", nrow(ppi_dt), "| in PPI:", sum(ppi_dt$in_ppi))
say("DONE")
