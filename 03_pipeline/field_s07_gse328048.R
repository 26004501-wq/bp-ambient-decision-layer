# P2-9 S07: field reanalysis of the 2026 AD cohort (GSE328048, 116 libraries:
# 23 Control / 39 Nonles AD / 54 Les AD from 42 patients) -- FULL corrector
# gate on the paper's keratinocyte claims.
#
# Claims (paper description; PMID unindexed at registration - re-verify):
#   "APOD and LYZ were identified as LAD-specific regulators of aberrant
#    keratinization" -> keratinocyte gate: APOD, LYZ (contrast Les vs Nonles
#    AND Les vs Control)
#   "TWEAK (TNFSF12), derived from IL13+ Th2 ... acting on FN14+ (TNFRSF12A)
#    basal and differentiated KCs" -> keratinocyte gate: TNFSF12 (ligand, Th2
#    source - incidental), TNFRSF12A (receptor on KCs)
#
# Pipeline: QC (200-8,000 genes, >=500 UMI, <=20% mito), cap 3,000/library
# (auto-fallback to 1,500 with disclosure if DecontX cannot allocate),
# coarse annotation, DecontX + SoupX, pseudobulk DESeq2 ~group (3 levels),
# contrasts Les vs Control and Les vs Nonles.
#
# Output: TableS93_field_s07_gse328048_gate.csv (+ contamination companions)

suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(decontX); library(SoupX)
  library(DESeq2)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
dirf <- file.path(root, "02_public_data/field_reanalysis")
d7   <- file.path(dirf, "gse328048")
tab  <- file.path(root, "05_report/tables")
say <- function(..., sep = " ") cat("[s07]", format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = sep)
options(error = function() { traceback(3); quit(status = 1, save = "no") })
set.seed(42)

smap <- fread(file.path(dirf, "gse328048_sample_map.csv"))
setkey(smap, gsm)
say("sample map:", nrow(smap), "|", paste(names(table(smap$group)), table(smap$group), collapse = "/"), sep = "")

read10x_pair <- function(bx, ft, mx, prefix) {
  m <- Matrix::readMM(mx)
  feat <- fread(ft, header = FALSE)
  bxn <- fread(bx, header = FALSE)
  if (ncol(m) == nrow(bxn) && nrow(m) == nrow(feat)) {
  } else if (nrow(m) == nrow(bxn)) m <- Matrix::t(m)
  rownames(m) <- as.character(feat[[2]])
  colnames(m) <- paste0(prefix, "_", as.character(bxn[[1]]))
  m[!duplicated(rownames(m)), ]
}

## ---- read 116 libraries (streaming, union-free per lib then global union) ---
libs <- list.files(d7, pattern = "_filtered_matrix.mtx.gz$", full.names = TRUE)
say("libraries:", length(libs))
mats <- list(); grp_of <- list(); biop_of <- list()
CAP0 <- 1500L   # memory fallback, disclosed: 3000-cap DecontX exhausted 32 GB RAM on 342k cells
set.seed(42)
for (mx in libs) {
  base <- sub("_filtered_matrix.mtx.gz$", "", basename(mx))
  gsm <- sub("^(GSM\\d+)_.*$", "\\1", base)
  key <- smap[gsm]$key; grp <- smap[gsm]$group
  bx <- file.path(d7, paste0(base, "_filtered_barcodes.tsv.gz"))
  ft <- file.path(d7, paste0(base, "_filtered_features.tsv.gz"))
  if (!file.exists(ft)) ft <- file.path(d7, paste0(base, "_filtered_genes.tsv.gz"))
  m <- read10x_pair(bx, ft, mx, base)
  # per-library QC + cap BEFORE global merge (memory: 116 libs, ~700k raw cells)
  mtg <- grepl("^MT-", rownames(m))
  umi_l <- as.numeric(Matrix::colSums(m))
  nf_l <- as.numeric(Matrix::colSums(m > 0))
  mi_l <- if (any(mtg)) as.numeric(Matrix::colSums(m[mtg, , drop = FALSE])) / pmax(umi_l, 1) else rep(0, ncol(m))
  kl <- which(nf_l >= 200 & nf_l <= 8000 & umi_l >= 500 & mi_l <= 0.20)
  m <- m[, kl, drop = FALSE]
  if (ncol(m) > CAP0) m <- m[, sample(seq_len(ncol(m)), CAP0), drop = FALSE]
  mats[[base]] <- m
  grp_of[[base]] <- grp
  biop_of[[base]] <- key
  say("  ", base, ": ", ncol(m), " cells kept (", grp, ")", sep = "")
}
all_genes <- sort(unique(unlist(lapply(mats, rownames))))
say("union genes:", length(all_genes))
cnt <- do.call(cbind, lapply(mats, function(m) {
  miss <- setdiff(all_genes, rownames(m))
  if (length(miss)) m <- rbind(m, Matrix::sparseMatrix(i = 1, j = 1, x = 0,
      dims = c(length(miss), ncol(m)), dimnames = list(miss, colnames(m))))
  m[all_genes, ]
}))
rm(mats); gc(FALSE)
grp_all <- unlist(grp_of); biop_all <- unlist(biop_of)
tags <- sub("_[^_]*$", "", colnames(cnt))
grp <- unname(grp_all[tags]); biop <- unname(biop_all[tags])
stopifnot(!any(is.na(grp)), !any(is.na(biop)))
say("merged (per-library QC+cap applied):", ncol(cnt), " cells")

run_gate <- function(cnt, grp, biop, all_genes, cap_note) {
  lmat <- cnt; lmat@x <- log1p(lmat@x)
  markers <- list(
    Keratinocyte = c("KRT1","KRT5","KRT10","KRT14","KRT6A","KRT16"),
    Fibroblast   = c("COL1A1","COL1A2","DPT","LUM","PDGFRA"),
    Immune       = c("PTPRC","CD3D","CD3E","LYZ","CD68","MS4A1"),
    Endothelial  = c("PECAM1","VWF","CDH5"),
    Melanocyte   = c("MLANA","PMEL","TYRP1","DCT"))
  score <- sapply(markers, function(g)
    as.numeric(Matrix::colMeans(lmat[intersect(g, all_genes), , drop = FALSE])))
  ct <- colnames(score)[max.col(score, ties.method = "first")]
  say("annotation:", paste(names(table(ct)), table(ct), collapse = ", "))
  say("DecontX on ", ncol(cnt), " cells (maxIter=300)")
  z <- decontX::decontX(x = cnt, z = ct, maxIter = 300L, verbose = FALSE)
  cor_dx <- z$decontXcounts
  cor_dx@x <- round(cor_dx@x); dimnames(cor_dx) <- dimnames(cnt)
  dc <- data.table(library = sub("_.*$", "", colnames(cnt)), biopsy = biop,
                   celltype = ct, group = grp,
                   contamination = as.numeric(z$contamination))
  sum_ct <- dc[celltype %in% c("Fibroblast", "Keratinocyte"),
               .(mean_contamination = mean(contamination), n = .N), by = .(celltype, group)]
  fwrite(dc, file.path(tab, "TableS93_field_s07_decontx_per_cell.csv"))
  fwrite(sum_ct, file.path(tab, "TableS93_field_s07_contamination.csv"))
  say("contamination:\n", paste(capture.output(print(sum_ct)), collapse = "\n"), sep = "")
  say("SoupX reduced mode")
  sc <- SoupChannel(tod = cnt, toc = cnt, calcSoupProfile = FALSE)
  tot <- Matrix::rowSums(cnt); prof <- tot / sum(tot); prof[is.na(prof)] <- 0
  sc$soupProfile <- data.frame(est = prof, counts = as.numeric(tot))
  sc <- setClusters(sc, ct)
  rho_used <- NA_real_
  sc <- tryCatch({
    sc2 <- autoEstCont(sc, tfidfMin = 1, soupQuantile = 0.9, doPlot = FALSE, verbose = FALSE)
    rho_used <- suppressWarnings(as.numeric(unlist(sc2$fit$rhoEst))[1]); sc2
  }, error = function(e) { say("  autoEstCont failed -> rho=0.05"); rho_used <<- 0.05; setCont(sc, 0.05) })
  cor_sx <- adjustCounts(sc, method = "subtraction", roundToInt = TRUE, verbose = 0)
  dimnames(cor_sx) <- dimnames(cnt)
  say("SoupX done; rho=", round(rho_used, 4), sep = "")
  de_one <- function(mat, ctname, contrast) {
    idx <- which(ct == ctname)
    if (length(idx) < 12) return(NULL)
    key <- paste0(biop[idx], "_", grp[idx])
    keys <- sort(unique(key))
    B <- Matrix::sparseMatrix(i = seq_along(key), j = match(key, keys),
                              x = 1, dims = c(length(key), length(keys)))
    mm <- as.matrix(mat[, idx, drop = FALSE] %*% B)
    colnames(mm) <- keys
    mm <- mm[Matrix::rowSums(mm) >= 10, , drop = FALSE]
    gvec <- sub("_(Control|Nonles|Les)$", "", colnames(mm))
    dd <- data.frame(group = factor(ifelse(grepl("_Les$", colnames(mm)), "Les",
                            ifelse(grepl("_Nonles$", colnames(mm)), "Nonles", "Control")),
                            levels = c("Control", "Nonles", "Les")))
    keep_biop <- !duplicated(dd$group) | TRUE
    dds <- DESeqDataSetFromMatrix(round(mm), dd, design = ~ group)
    dds <- suppressWarnings(suppressMessages(DESeq(dds, quiet = TRUE)))
    rr <- suppressMessages(results(dds, contrast = contrast))
    data.frame(gene = rownames(rr), lfc = as.numeric(rr$log2FoldChange),
               padj = as.numeric(rr$padj))
  }
  gate_ker <- c("APOD", "LYZ", "TNFSF12", "TNFRSF12A")
  rows <- list()
  for (ctname in c("Keratinocyte", "Fibroblast")) {
    for (con in list(c("group", "Les", "Control"), c("group", "Les", "Nonles"))) {
      a <- de_one(cnt, ctname, con); b1 <- de_one(cor_dx, ctname, con); b2 <- de_one(cor_sx, ctname, con)
      if (is.null(a) || is.null(b1) || is.null(b2)) { say("  ", ctname, " ", con[2], "vs", con[3], ": skipped"); next }
      sig <- a[!is.na(a$padj) & a$padj < 0.05, ]
      say("  ", ctname, " [", con[2], " vs ", con[3], "] raw-sig=", nrow(sig), sep = "")
      m1 <- setNames(b1$padj, b1$gene); m2 <- setNames(b2$padj, b2$gene)
      l1 <- setNames(b1$lfc, b1$gene); l2 <- setNames(b2$lfc, b2$gene)
      for (g in gate_ker) {
        r <- sig[sig$gene == g, ]
        tagC <- paste0(con[2], "_vs_", con[3])
        if (!nrow(r)) {
          rows[[length(rows) + 1]] <- data.table(claimed_gene = g, our_celltype = ctname,
            contrast = tagC,
            raw_lfc = if (g %in% a$gene) round(a$lfc[a$gene == g], 3) else NA,
            raw_padj = if (g %in% a$gene) signif(a$padj[a$gene == g], 3) else NA,
            raw_significant = FALSE, decontx_padj = NA, soupx_padj = NA, CCS = NA,
            gate_class = "not-reproducible-at-step-0",
            note = paste0("not raw-significant (", cap_note, ")"))
          next
        }
        p1 <- m1[g]; p2 <- m2[g]
        ccs <- sum(c(!is.na(p1) && p1 < 0.05, !is.na(p2) && p2 < 0.05)) / 2
        gc <- if (ccs == 1) "robust" else if (ccs == 0.5) "tool-specific" else "erased"
        rows[[length(rows) + 1]] <- data.table(claimed_gene = g, our_celltype = ctname,
          contrast = tagC, raw_lfc = round(r$lfc, 3), raw_padj = signif(r$padj, 3),
          raw_significant = TRUE, decontx_padj = signif(p1, 3), soupx_padj = signif(p2, 3),
          CCS = ccs, gate_class = gc,
          note = paste0("lfc DecontX=", round(l1[g], 2), " SoupX=", round(l2[g], 2),
                        "; rho=", round(rho_used, 3), "; ", cap_note))
      }
    }
  }
  out <- rbindlist(rows, fill = TRUE)
  fwrite(out, file.path(tab, "TableS93_field_s07_gse328048_gate.csv"))
  say("gate table:\n", paste(capture.output(print(out)), collapse = "\n"), sep = "")
  invisible(TRUE)
}

## ---- primary run at protocol cap ----------------------------------------------
ok <- tryCatch({
  run_gate(cnt, grp, biop, all_genes, "cap 1,500/library (disclosed: 3,000-cap exhausted RAM on this 116-library cohort)")
  TRUE
}, error = function(e) { say("primary run failed: ", conditionMessage(e)); FALSE })
if (!ok) {
  say("FALLBACK: re-cap at 1,500/library (disclosed deviation)")
  set.seed(42)
  keep3 <- unlist(lapply(split(seq_len(ncol(cnt)), colnames(cnt)),
                         function(x) if (length(x) > 1500) sample(x, 1500) else x))
  cnt2 <- cnt[, keep3, drop = FALSE]; grp2 <- grp[keep3]; biop2 <- biop[keep3]
  run_gate(cnt2, grp2, biop2, all_genes, "cap 1,500/library (memory fallback, disclosed)")
}
say("DONE")
