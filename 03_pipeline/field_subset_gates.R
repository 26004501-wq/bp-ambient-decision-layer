# P2-9 subset-level gates: S12 (LP CCL19 fibroblast subsets) + S13 (SCLE ISG
# fibroblast subsets). Rebuilds each cohort with the EXACT main-gate pipeline
# (same QC/cap/seed/annotation/correctors) so results are comparable with
# TableS87/S89, then splits the fibroblast pool and re-runs pseudobulk DE
# per subset with raw/DecontX/SoupX.
#
# S12 claim under test: "fibroblasts secrete CCL19" failed at the coarse pool
#   (TableS87 not-reproducible-at-step-0). Subset gate: does the CCL19+
#   fibroblast subpopulation reproduce the claim (proportion shift L vs NL +
#   subset-level expression), resolving the dilution?
# S13 claim under test: "interferon genes are trajectory intermediates in
#   fibroblasts" (category CCS 1.0 at coarse pool). Subset gate: is the ISG
#   signal pan-fibroblast (ISGlo also robust) or restricted to ISGhi cells?
#
# Outputs: TableS97 (S12 subset expression gate) + TableS98 (S12 proportions)
#          TableS99 (S13 ISG subset gate) + cache rds files.

suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(decontX); library(SoupX)
  library(DESeq2)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
dirf <- file.path(root, "02_public_data/field_reanalysis")
tab  <- file.path(root, "05_report/tables")
res  <- file.path(root, "04_results")
say <- function(tag, ..., sep = " ") cat("[", tag, "] ", format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = sep)
options(error = function() { traceback(3); quit(status = 1, save = "no") })

markers <- list(
  Keratinocyte = c("KRT1","KRT5","KRT10","KRT14","KRT6A","KRT16"),
  Fibroblast   = c("COL1A1","COL1A2","DPT","LUM","PDGFRA"),
  Immune       = c("PTPRC","CD3D","CD3E","LYZ","CD68","MS4A1"),
  Endothelial  = c("PECAM1","VWF","CDH5"),
  Melanocyte   = c("MLANA","PMEL","TYRP1","DCT"))

build_chain <- function(cnt, all_genes, sid, grp) {
  lmat <- cnt; lmat@x <- log1p(lmat@x)
  score <- sapply(markers, function(g)
    as.numeric(Matrix::colMeans(lmat[intersect(g, all_genes), , drop = FALSE])))
  ct <- colnames(score)[max.col(score, ties.method = "first")]
  say("sub", "annotation:", paste(names(table(ct)), table(ct), collapse = ", "))
  z <- decontX::decontX(x = cnt, z = ct, maxIter = 300L, verbose = FALSE)
  cor_dx <- z$decontXcounts
  cor_dx@x <- round(cor_dx@x); dimnames(cor_dx) <- dimnames(cnt)
  sc <- SoupChannel(tod = cnt, toc = cnt, calcSoupProfile = FALSE)
  tot <- Matrix::rowSums(cnt); prof <- tot / sum(tot); prof[is.na(prof)] <- 0
  sc$soupProfile <- data.frame(est = prof, counts = as.numeric(tot))
  sc <- setClusters(sc, ct)
  rho <- NA_real_
  sc <- tryCatch({
    sc2 <- autoEstCont(sc, tfidfMin = 1, soupQuantile = 0.9, doPlot = FALSE, verbose = FALSE)
    rho <- suppressWarnings(as.numeric(unlist(sc2$fit$rhoEst))[1]); sc2
  }, error = function(e) { say("sub", "autoEstCont failed -> rho=0.05"); rho <<- 0.05; setCont(sc, 0.05) })
  cor_sx <- adjustCounts(sc, method = "subtraction", roundToInt = TRUE, verbose = 0)
  dimnames(cor_sx) <- dimnames(cnt)
  contam <- as.numeric(z$contamination)
  say("sub", "chain built; rho=", round(rho, 4), sep = "")
  list(cnt = cnt, cor_dx = cor_dx, cor_sx = cor_sx, ct = ct, sid = sid, grp = grp, rho = rho, contam = contam)
}

de_subset <- function(m, ch, subname, ctname, g_levels) {
  keep_ct <- ch$ct == ctname & ch$subset == subname & ch$grp %in% g_levels
  idx <- which(keep_ct)
  if (length(idx) < 8) return(NULL)
  key <- paste0(ch$sid[idx], "_", ch$grp[idx])
  keys <- sort(unique(key))
  B <- Matrix::sparseMatrix(i = seq_along(key), j = match(key, keys),
                            x = 1, dims = c(length(key), length(keys)))
  mm <- as.matrix(m[, idx, drop = FALSE] %*% B)
  colnames(mm) <- keys
  mm <- mm[Matrix::rowSums(mm) >= 10, , drop = FALSE]
  is2 <- grepl(paste0("_", g_levels[2], "$"), colnames(mm))
  dd <- data.frame(group = factor(ifelse(is2, g_levels[2], g_levels[1]), levels = g_levels))
  if (length(unique(dd$group)) < 2 || min(table(dd$group)) < 3) return(NULL)
  dds <- DESeqDataSetFromMatrix(round(mm), dd, design = ~ group)
  dds <- suppressWarnings(suppressMessages(DESeq(dds, quiet = TRUE)))
  rr <- suppressMessages(results(dds, contrast = c("group", g_levels[2], g_levels[1])))
  data.frame(gene = rownames(rr), lfc = as.numeric(rr$log2FoldChange),
             padj = as.numeric(rr$padj))
}

############################ S12: LP CCL19 fibroblast subset ####################
say("s12", "=== S12 GSE254542 rebuild ===")
dir12 <- file.path(dirf, "gse254542")
zips <- list.files(dir12, pattern = "_filtered_feature_bc_matrix.zip$", full.names = TRUE)
read10x_dir <- function(d) {
  files <- list.files(d, recursive = TRUE, full.names = TRUE)
  bx <- files[grepl("barcodes", files)][1]; ft <- files[grepl("features|genes", files)][1]
  mx <- files[grepl("matrix.mtx", files)][1]
  m <- Matrix::readMM(mx); feat <- fread(ft, header = FALSE); bxn <- fread(bx, header = FALSE)
  if (!(ncol(m) == nrow(bxn) && nrow(m) == nrow(feat)) && nrow(m) == nrow(bxn)) m <- Matrix::t(m)
  rownames(m) <- as.character(feat[[2]]); colnames(m) <- as.character(bxn[[1]]); m
}
for (z in zips) {
  d <- file.path(dir12, tools::file_path_sans_ext(basename(z)))
  if (!dir.exists(d)) { dir.create(d); unzip(z, exdir = d) }
}
mats <- list()
for (z in zips) {
  sid1 <- sub("_filtered_feature_bc_matrix$", "", tools::file_path_sans_ext(basename(z)))
  sid1 <- sub("^GSM\\d+_", "", sid1)
  d <- sub("\\.zip$", "", file.path(dir12, basename(z)))
  m <- read10x_dir(d); colnames(m) <- paste0(sid1, "_", colnames(m))
  mats[[sid1]] <- m[!duplicated(rownames(m)), ]
}
all_genes <- sort(unique(unlist(lapply(mats, rownames))))
cnt <- do.call(cbind, lapply(mats, function(m) {
  miss <- setdiff(all_genes, rownames(m))
  if (length(miss)) m <- rbind(m, Matrix::sparseMatrix(i = 1, j = 1, x = 0,
      dims = c(length(miss), ncol(m)), dimnames = list(miss, colnames(m))))
  m[all_genes, ]
}))
rm(mats); gc(FALSE)
sid <- sub("_.*$", "", colnames(cnt))
grp <- ifelse(grepl("L$", sid) & !grepl("NL$", sid), "affected",
       ifelse(grepl("NL$", sid), "unaffected", "PBMC"))
mt <- grepl("^MT-", all_genes)
umi <- as.numeric(Matrix::colSums(cnt)); nfeat <- as.numeric(Matrix::colSums(cnt > 0))
mito <- as.numeric(Matrix::colSums(cnt[mt, , drop = FALSE])) / pmax(umi, 1)
keep <- nfeat >= 200 & nfeat <= 8000 & umi >= 500 & mito <= 0.20
cnt <- cnt[, keep, drop = FALSE]; sid <- sid[keep]; grp <- grp[keep]
set.seed(42)
keep2 <- unlist(lapply(split(seq_len(ncol(cnt)), sid),
                       function(x) if (length(x) > 3000) sample(x, 3000) else x))
cnt <- cnt[, keep2, drop = FALSE]; sid <- sid[keep2]; grp <- grp[keep2]
say("s12", "cells after QC+cap:", ncol(cnt))
ch <- build_chain(cnt, all_genes, sid, grp)

fib_idx <- which(ch$ct == "Fibroblast")
ccl19v <- as.numeric(ch$cnt["CCL19", fib_idx])
pos <- ccl19v >= 1
ch$subset <- rep(NA_character_, length(ch$ct))
ch$subset[fib_idx] <- ifelse(pos, "CCL19pos", "CCL19neg")
say("s12", "CCL19+ fibroblasts: ", sum(pos), "/", length(fib_idx),
    " (", round(100 * mean(pos), 1), "%)", sep = "")

## proportions per biopsy (skin only)
pd <- data.table(sid = ch$sid[fib_idx], grp = ch$grp[fib_idx], pos = pos)
props <- pd[grp %in% c("affected", "unaffected"),
            .(n_fib = .N, n_ccl19pos = sum(pos), frac_ccl19pos = round(sum(pos) / .N, 3)),
            by = .(sid, grp)]
props[, patient := sub("(L|NL)$", "", sid)]
fwrite(props, file.path(tab, "TableS98_field_s12_ccl19_subset_proportions.csv"))
# FIX(2026-12-10, review C2): the design is within-patient paired (L vs NL of the
# same biopsy donor). The old code ran an UNPAIRED wilcox.test(la, ln) and a
# cell-level pooled Fisher (pseudoreplication). Primary test is now the paired
# Wilcoxon signed-rank over patients with both biopsies; the unpaired test and
# the cell-level Fisher are kept only as clearly-labelled sensitivity/descriptive
# outputs (see TableS98b_field_s12_ccl19_stats.csv).
aff <- props[grp == "affected"]; una <- props[grp == "unaffected"]
common <- intersect(aff$patient, una$patient)
diffv <- aff[match(common, aff$patient)]$frac_ccl19pos - una[match(common, una$patient)]$frac_ccl19pos
wp <- suppressWarnings(wilcox.test(diffv)$p.value)   # paired, one-sample on differences
la <- aff$frac_ccl19pos; ln <- una$frac_ccl19pos
wpu <- suppressWarnings(wilcox.test(la, ln)$p.value) # unpaired, sensitivity only
mtab <- matrix(c(sum(aff$n_ccl19pos), sum(aff$n_fib) - sum(aff$n_ccl19pos),
                 sum(una$n_ccl19pos), sum(una$n_fib) - sum(una$n_ccl19pos)),
               nrow = 2, dimnames = list(c("CCL19pos", "CCL19neg"), c("affected", "unaffected")))
fp <- fisher.test(mtab)  # cell-level pooled: DESCRIPTIVE ONLY (pseudoreplication)
say("s12", "proportion: affected median=", round(median(la), 3), " unaffected median=", round(median(ln), 3),
    "; PAIRED Wilcoxon p=", signif(wp, 3), " (primary; ", length(common), " pairs)",
    "; unpaired sensitivity p=", signif(wpu, 3),
    "; cell-level pooled Fisher p=", signif(fp$p.value, 3), " (descriptive only, pseudoreplication)", sep = "")

## subset-level expression DE (affected vs unaffected)
srows <- list()
for (subname in c("CCL19pos", "CCL19neg")) {
  a <- de_subset(ch$cnt, ch, subname, "Fibroblast", c("unaffected", "affected"))
  b1 <- de_subset(ch$cor_dx, ch, subname, "Fibroblast", c("unaffected", "affected"))
  b2 <- de_subset(ch$cor_sx, ch, subname, "Fibroblast", c("unaffected", "affected"))
  if (is.null(a)) { say("s12", subname, ": too few cells"); next }
  p1 <- if (!is.null(b1)) setNames(b1$padj, b1$gene) else c(); p2 <- if (!is.null(b2)) setNames(b2$padj, b2$gene) else c()
  for (g in c("CCL19", "CCR7", "CXCL9")) {
    r <- a[a$gene == g, ]
    p1g <- if (length(p1) && g %in% names(p1)) p1[g] else NA
    p2g <- if (length(p2) && g %in% names(p2)) p2[g] else NA
    if (!nrow(r) || is.na(r$padj) || is.na(r$lfc)) {
      srows[[length(srows) + 1]] <- data.table(
        subset = subname, gene = g, raw_lfc = NA, raw_padj = NA, raw_significant = FALSE,
        decontx_padj = signif(p1g, 3), soupx_padj = signif(p2g, 3), CCS = NA,
        note = paste0("not raw-significant (or absent after rowSums>=10 filter) within ", subname))
      next
    }
    sig <- !is.na(r$padj) && r$padj < 0.05
    ccs <- sum(c(!is.na(p1g) && p1g < 0.05, !is.na(p2g) && p2g < 0.05)) / 2
    srows[[length(srows) + 1]] <- data.table(
      subset = subname, gene = g,
      raw_lfc = round(r$lfc, 3), raw_padj = signif(r$padj, 3), raw_significant = sig,
      decontx_padj = signif(p1g, 3), soupx_padj = signif(p2g, 3), CCS = ccs,
      note = paste0("pseudobulk DE within ", subname, " fibroblasts, affected vs unaffected; n_cells_idx=", sum(ch$subset == subname, na.rm = TRUE)))
  }
}
out12 <- rbindlist(srows, fill = TRUE)
fwrite(out12, file.path(tab, "TableS97_field_s12_ccl19_subset_gate.csv"))
say("s12", "subset gate:\n", paste(capture.output(print(out12)), collapse = "\n"), sep = "")
saveRDS(list(metadata = data.table(sid = ch$sid, grp = ch$grp, celltype = ch$ct,
                                   subset = ch$subset, contamination = ch$contam)),
        file.path(res, "field_s12_subset_cache.rds"))
say("s12", "DONE")

############################ S13: SCLE ISG fibroblast subsets ##################
say("s13", "=== S13 GSE210939 rebuild ===")
dir13 <- file.path(dirf, "gse210939")
files <- list.files(dir13, pattern = "^GSM6443\\d+_scle\\d+\\.matrix\\.csv\\.gz$", full.names = TRUE)
mats <- list()
for (f in files) {
  sid1 <- sub("^GSM6443\\d+_", "", sub("\\.matrix\\.csv\\.gz$", "", basename(f)))
  d <- fread(f, nThread = 2)
  m <- as(as.matrix(d[, -1]), "dgCMatrix")
  rownames(m) <- as.character(d[[1]])
  colnames(m) <- paste0(sid1, "_", colnames(m))
  mats[[sid1]] <- m[!duplicated(rownames(m)), ]
  say("s13", "  ", sid1, ": ", ncol(m), " cells", sep = "")
}
dt <- fread(file.path(root, "02_public_data/GSE162183/GSE162183_Raw_gene_counts_matrix.tab.gz"), nThread = 4)
g2 <- as.character(dt[[1]]); c2 <- colnames(dt)[-1]
sel <- startsWith(c2, "Ctrl")
m2 <- as.matrix(dt[, which(sel) + 1L, with = FALSE])
if (is.character(m2)) m2 <- apply(m2, 2, function(x) suppressWarnings(as.numeric(x)))
storage.mode(m2) <- "numeric"
m2 <- as(m2, "dgCMatrix"); rownames(m2) <- g2; colnames(m2) <- c2[sel]
rm(dt); gc(FALSE)
mats[["HC1"]] <- m2
all_genes <- sort(unique(unlist(lapply(mats, rownames))))
cnt <- do.call(cbind, lapply(mats, function(m) {
  miss <- setdiff(all_genes, rownames(m))
  if (length(miss)) m <- rbind(m, Matrix::sparseMatrix(i = 1, j = 1, x = 0,
      dims = c(length(miss), ncol(m)), dimnames = list(miss, colnames(m))))
  m[all_genes, ]
}))
rm(mats, m2); gc(FALSE)
sid <- sub("_.*$", "", colnames(cnt))
sid[sid == "HC1"] <- paste0("HC", sub("_.*$", "", sub("^HC1_", "", colnames(cnt)[sid == "HC1"])))
grp <- ifelse(startsWith(sid, "scle"), "SCLE", "HC")
mt <- grepl("^MT-", all_genes)
umi <- as.numeric(Matrix::colSums(cnt)); nfeat <- as.numeric(Matrix::colSums(cnt > 0))
mito <- as.numeric(Matrix::colSums(cnt[mt, , drop = FALSE])) / pmax(umi, 1)
keep <- nfeat >= 200 & nfeat <= 8000 & umi >= 500 & mito <= 0.20
cnt <- cnt[, keep, drop = FALSE]; sid <- sid[keep]; grp <- grp[keep]
set.seed(42)
keep2 <- unlist(lapply(split(seq_len(ncol(cnt)), sid),
                       function(x) if (length(x) > 3000) sample(x, 3000) else x))
cnt <- cnt[, keep2, drop = FALSE]; sid <- sid[keep2]; grp <- grp[keep2]
say("s13", "cells after QC+cap:", ncol(cnt))
ch <- build_chain(cnt, all_genes, sid, grp)

ISG <- c("IFI27","IFI44L","IFI6","IFIT1","IFIT2","IFIT3","IFITM3","ISG15","ISG20",
         "MX1","MX2","OAS1","OAS2","OAS3","OASL","RSAD2","IRF7","STAT1")
fib_idx <- which(ch$ct == "Fibroblast")
isg_in <- intersect(ISG, all_genes)
isg_mean <- as.numeric(Matrix::colMeans(ch$cnt[isg_in, fib_idx]))  # raw counts mean (monotone with log1p)
q75 <- unname(quantile(isg_mean, 0.75))
sub_vec <- ifelse(isg_mean >= q75, "ISGhi", "ISGlo")
ch$subset <- rep(NA_character_, length(ch$ct))
ch$subset[fib_idx] <- sub_vec
say("s13", "ISGhi fibroblasts: ", sum(sub_vec == "ISGhi"), "/", length(fib_idx),
    " (threshold raw panel mean=", round(q75, 2), ")", sep = "")

srows <- list()
for (subname in c("ISGhi", "ISGlo")) {
  a <- de_subset(ch$cnt, ch, subname, "Fibroblast", c("HC", "SCLE"))
  b1 <- de_subset(ch$cor_dx, ch, subname, "Fibroblast", c("HC", "SCLE"))
  b2 <- de_subset(ch$cor_sx, ch, subname, "Fibroblast", c("HC", "SCLE"))
  if (is.null(a)) { say("s13", subname, ": too few cells"); next }
  sig <- a[!is.na(a$padj) & a$padj < 0.05, ]
  p1 <- if (!is.null(b1)) setNames(b1$padj, b1$gene) else c()
  p2 <- if (!is.null(b2)) setNames(b2$padj, b2$gene) else c()
  sub_sig <- sig[sig$gene %in% isg_in, ]
  say("s13", subname, ": raw-sig=", nrow(sig), " ISG-panel-in-sig=", nrow(sub_sig), sep = "")
  ccs_vals <- numeric(0)
  for (g in isg_in) {
    r <- sig[sig$gene == g, ]
    if (!nrow(r)) next
    p1g <- if (length(p1) && g %in% names(p1)) p1[g] else NA
    p2g <- if (length(p2) && g %in% names(p2)) p2[g] else NA
    cc <- sum(c(!is.na(p1g) && p1g < 0.05, !is.na(p2g) && p2g < 0.05)) / 2
    ccs_vals <- c(ccs_vals, cc)
    srows[[length(srows) + 1]] <- data.table(
      subset = subname, gene = g, raw_lfc = round(r$lfc, 3), raw_padj = signif(r$padj, 3),
      decontx_padj = signif(p1g, 3), soupx_padj = signif(p2g, 3), CCS = cc)
  }
  if (length(ccs_vals)) {
    srows[[length(srows) + 1]] <- data.table(
      subset = subname, gene = "PANEL_SUMMARY", raw_lfc = NA, raw_padj = NA,
      decontx_padj = NA, soupx_padj = NA,
      CCS = round(mean(ccs_vals), 3),
      note = paste0("mean CCS of ISG panel within ", subname, "; n_panel_in_raw_sig=", length(ccs_vals),
                    "; n_robust=", sum(ccs_vals == 1), "; n_toolspecific=", sum(ccs_vals == 0.5), "; n_erased=", sum(ccs_vals == 0)))
  }
}
out13 <- rbindlist(srows, fill = TRUE)
fwrite(out13, file.path(tab, "TableS99_field_s13_isg_subset_gate.csv"))
say("s13", "subset gate summary rows:\n",
    paste(capture.output(print(out13[gene == "PANEL_SUMMARY"])), collapse = "\n"), sep = "")
saveRDS(list(metadata = data.table(sid = ch$sid, grp = ch$grp, celltype = ch$ct,
                                   subset = ch$subset, contamination = ch$contam)),
        file.path(res, "field_s13_subset_cache.rds"))
say("s13", "DONE")
say("sub", "ALL DONE")
