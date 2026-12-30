# P2-9 S04 (GSE147424, He 2020 AD): PROXY-LEVEL gate.
#
# Data-type finding (2026-12-07): the deposited "clean data" TXTs are
# NON-INTEGER transformed matrices (cell sums 462-4,162, gene-wise transform
# suspected, values 0.30-8.72). They are NOT raw counts -> DecontX/SoupX are
# not applicable -> the claim gate runs at proxy level:
#   - coarse annotation on transformed values (marker-module argmax)
#   - pseudobulk means per sample x cell type (LS n=4 vs H n=8)
#   - direction tests (rank-sum) for the claimed fibroblast genes
#   - keratin-panel contamination proxy for context
# gate_class = "not-gateable-normalized-data (direction-only)".
# Output: TableS86_field_s04_gse147424_proxy.csv

suppressPackageStartupMessages({ library(data.table); library(Matrix) })
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
dir  <- file.path(root, "02_public_data/field_reanalysis/gse147424")
tab  <- file.path(root, "05_report/tables")
say <- function(...) cat("[s04proxy]", format(Sys.time(), "%H:%M:%S"), ..., "\n")

files <- list.files(dir, pattern = "clean.data.txt.gz$", full.names = TRUE)
say("files:", length(files))

## group map from GSM order (GEO S1..S17) --------------------------------------
groups <- c(S1 = "LS", S2 = "LS", S3 = "NL", S4 = "H", S5 = "LS", S6 = "H",
            S7 = "LS", S8 = "H", S9 = "H", S10 = "H", S11 = "NL", S12 = "H",
            S13 = "H", S14 = "NL", S15 = "NL", S16 = "NL", S17 = "H")

mats <- list()
for (f in files) {
  d <- fread(f, nThread = 2)
  sid <- sub("^S\\d+_.*", paste0("\\1", ""), colnames(d)[-1][1])
  sid <- sub("_.*$", "", colnames(d)[-1][1])
  genes <- as.character(d[[1]])
  m <- as(as.matrix(d[, -1]), "dgCMatrix")
  rownames(m) <- genes
  colnames(m) <- paste0(sid, "_", sub("^\\S+?_", "", colnames(d)[-1]))
  mats[[sid]] <- m
  say("  ", sid, ": ", nrow(m), " genes x ", ncol(m), " cells, group=", groups[[sid]], sep = "")
}
all_genes <- sort(unique(unlist(lapply(mats, rownames))))
say("union genes:", length(all_genes))
cnt <- do.call(cbind, lapply(mats, function(m) {
  miss <- setdiff(all_genes, rownames(m))
  if (length(miss)) m <- rbind(m, Matrix::sparseMatrix(i = 1, j = 1, x = 0, dims = c(length(miss), ncol(m)), dimnames = list(miss, colnames(m))))
  m[all_genes, ]
}))
rm(mats); gc(FALSE)
sid <- sub("_.*$", "", colnames(cnt))
grp <- unname(groups[sid])
say("total cells:", ncol(cnt), "| LS:", sum(grp == "LS"), " NL:", sum(grp == "NL"), " H:", sum(grp == "H"))

## coarse annotation on transformed values (log1p then marker means) ----------
markers <- list(
  Keratinocyte = c("KRT1","KRT5","KRT10","KRT14","KRT6A","KRT16"),
  Fibroblast   = c("COL1A1","COL1A2","DPT","LUM","PDGFRA"),
  Immune       = c("PTPRC","CD3D","CD3E","LYZ","CD68","MS4A1"),
  Endothelial  = c("PECAM1","VWF","CDH5"))
lmat <- cnt; lmat@x <- log1p(lmat@x)   # stays sparse: log1p(0)=0
score <- sapply(markers, function(g) as.numeric(Matrix::colMeans(lmat[intersect(g, all_genes), , drop = FALSE])))
ct <- colnames(score)[max.col(score, ties.method = "first")]
say("annotation:", paste(names(table(ct)), table(ct), collapse = ", "))

## keratin-panel proxy ---------------------------------------------------------
kerp <- intersect(c("KRT1","KRT5","KRT10","KRT14","KRT6A","KRT16"), all_genes)
pos <- colMeans(lmat[kerp, , drop = FALSE] > 0)
pxy <- data.table(sample_id = sid, group = grp, celltype = ct,
                  keratin_positive = pos > 0)
pxy_sum <- pxy[celltype %in% c("Fibroblast", "Keratinocyte"),
               .(n_cells = .N, keratin_positive_frac = mean(keratin_positive)),
               by = .(celltype, group)]
fwrite(pxy_sum, file.path(tab, "TableS86_field_s04_keratin_proxy.csv"))
say("keratin proxy:\n", paste(capture.output(print(pxy_sum)), collapse = "\n"), sep = "")

## pseudobulk means per sample x celltype and direction tests ------------------
pbulk <- function(ctname) {
  idx <- which(ct == ctname)
  key <- paste0(sid[idx], "_", grp[idx])
  keys <- sort(unique(key))
  B <- Matrix::sparseMatrix(i = seq_along(key), j = match(key, keys),
                            x = 1, dims = c(length(key), length(keys)))
  agg <- as.matrix(lmat[, idx, drop = FALSE] %*% B)
  colnames(agg) <- keys
  agg
}
gate_genes <- c("COL6A5", "COL18A1", "CCL2", "CCL19")
rows <- list()
for (ctname in c("Fibroblast", "Keratinocyte")) {
  pb <- pbulk(ctname)
  gvec <- sub("_[A-Z]+$", "", rownames(pb))
  for (g in gate_genes) {
    if (!(g %in% rownames(pb))) {
      rows[[length(rows) + 1]] <- data.table(claimed_gene = g, our_celltype = ctname,
        note = "gene absent from deposited gene universe"); next
    }
    v <- pb[g, ]
    ls <- v[grepl("_LS$", names(v))]; hh <- v[grepl("_H$", names(v))]
    if (length(ls) < 3 || length(hh) < 3) next
    wt <- suppressWarnings(wilcox.test(ls, hh, exact = FALSE))
    l2 <- mean(ls) - mean(hh)   # on the transformed scale; direction only
    rows[[length(rows) + 1]] <- data.table(claimed_gene = g, our_celltype = ctname,
      n_LS = length(ls), n_H = length(hh),
      mean_LS_transformed = round(mean(ls), 4), mean_H_transformed = round(mean(hh), 4),
      direction_log2diff_transformed = round(l2, 4),
      wilcox_p = signif(wt$p.value, 3),
      gate_class = "not-gateable-normalized-data (direction-only)",
      note = paste0("claimed cell type: fibroblast; direction LS>H: ", l2 > 0))
  }
}
out <- rbindlist(rows, fill = TRUE)
fwrite(out, file.path(tab, "TableS86_field_s04_gse147424_proxy.csv"))
say("gate table:\n", paste(capture.output(print(out)), collapse = "\n"), sep = "")
say("DONE")
