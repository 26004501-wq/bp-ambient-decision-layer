# P2-9 S07 v2 (REVISION 2026-12-10): patient-blocked re-analysis of the 2026 AD
# cohort (GSE328048, 116 libraries / 72 subjects: 52 AD patients + 20
# control-only; 3 AD patients [6726, 6788, 7824] also contributed a Control
# biopsy -- disclosed). Fixes the review finding C3: the original run used
# pseudobulk key = biopsy x group with design ~group, i.e. library-level units
# and no patient blocking. This v2 keeps library-level pseudobulk (1 library =
# 1 deposited sample = 1 biopsy piece) but blocks on patient:
#     design = ~ patient + group
#     contrasts: Les vs Control, Les vs Nonles
# The LYZ ambient probe is additionally aggregated to patient level
# (TableS96c); the library-level probe (TableS96) is unchanged.
#
# NOTE on "42 patients": the registry note says "42 patients", which is not
# reproducible from the deposit metadata; the SOFT titles yield 72 subjects
# (52 with >=1 Les/Nonles sample, 20 Control-only). Disclosed in the
# revision delta report; registry note corrected.
#
# Pipeline identical to v1 otherwise: QC (200-8,000 genes, >=500 UMI, <=20%
# mito), cap 1,500/library (disclosed memory fallback), coarse-lineage
# annotation, DecontX (maxIter 300) + reduced-mode SoupX, seed 42.
#
# v2.1 performance + design revision (2026-12-10, after the first patient-
# blocked run proved ~19 min/DESeq2 fit with 74 design parameters):
#   * corrected matrices are cached to 04_results/field_s07_chain_v2_cache.rds
#     (cor_dx/cor_sx/metadata) so DecontX+SoupX never rerun needlessly;
#   * DE units are PATIENT x GROUP aggregates (sum of capped libraries):
#       - Les vs Nonles: paired design ~patient+group over the 30 patients
#         contributing both biopsy types (30x2 units);
#       - Les vs Control: between-subject ~group over subject-independent
#         units, excluding the 3 mixed-subject patients (6726/6788/7824)
#         who contributed both a Les and a Control biopsy (disclosed);
#   * the LYZ ambient probe is additionally aggregated to patient level
#     (TableS96c); the library-level probe (TableS96) is unchanged.

suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(decontX); library(SoupX)
  library(DESeq2)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
dirf <- file.path(root, "02_public_data/field_reanalysis")
d7   <- file.path(dirf, "gse328048")
tab  <- file.path(root, "05_report/tables")
say <- function(..., sep = " ") cat("[s07v2]", format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = sep)
options(error = function() { traceback(3); quit(status = 1, save = "no") })
set.seed(42)

smap <- fread(file.path(dirf, "gse328048_sample_map.csv"))
setkey(smap, gsm)
stopifnot(all(c("gsm", "key", "group", "patient") %in% names(smap)))
say("sample map:", nrow(smap), "| subjects:", length(unique(smap$patient)),
    "|", paste(names(table(smap$group)), table(smap$group), collapse = "/"), sep = "")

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

CACHE <- file.path(root, "04_results", "field_s07_chain_v2_cache.rds")
libs <- list.files(d7, pattern = "_filtered_matrix.mtx.gz$", full.names = TRUE)
say("libraries:", length(libs))
mats <- list(); grp_of <- list(); biop_of <- list(); pat_of <- list()
CAP0 <- 1500L   # memory fallback, disclosed: 3000-cap DecontX exhausted 32 GB RAM on 342k cells
set.seed(42)
for (mx in libs) {
  base <- sub("_filtered_matrix.mtx.gz$", "", basename(mx))
  gsm <- sub("^(GSM\\d+)_.*$", "\\1", base)
  key <- smap[gsm]$key; grp <- smap[gsm]$group; pt <- smap[gsm]$patient
  bx <- file.path(d7, paste0(base, "_filtered_barcodes.tsv.gz"))
  ft <- file.path(d7, paste0(base, "_filtered_features.tsv.gz"))
  if (!file.exists(ft)) ft <- file.path(d7, paste0(base, "_filtered_genes.tsv.gz"))
  m <- read10x_pair(bx, ft, mx, base)
  mtg <- grepl("^MT-", rownames(m))
  umi_l <- as.numeric(Matrix::colSums(m))
  nf_l <- as.numeric(Matrix::colSums(m > 0))
  mi_l <- if (any(mtg)) as.numeric(Matrix::colSums(m[mtg, , drop = FALSE])) / pmax(umi_l, 1) else rep(0, ncol(m))
  kl <- which(nf_l >= 200 & nf_l <= 8000 & umi_l >= 500 & mi_l <= 0.20)
  m <- m[, kl, drop = FALSE]
  if (ncol(m) > CAP0) m <- m[, sample(seq_len(ncol(m)), CAP0), drop = FALSE]
  mats[[base]] <- m
  grp_of[[base]] <- grp; biop_of[[base]] <- key; pat_of[[base]] <- pt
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
grp_all <- unlist(grp_of); biop_all <- unlist(biop_of); pat_all <- unlist(pat_of)
tags <- sub("_[^_]*$", "", colnames(cnt))
grp <- unname(grp_all[tags]); biop <- unname(biop_all[tags]); patv <- unname(pat_all[tags])
stopifnot(!any(is.na(grp)), !any(is.na(biop)), !any(is.na(patv)))
say("merged (per-library QC+cap applied):", ncol(cnt), " cells | subjects:", length(unique(patv)))

## ---- coarse annotation + correctors (v2.1: cached) --------------------------
if (file.exists(CACHE)) {
  say("loading cached corrected chain: ", CACHE)
  ch <- readRDS(CACHE)
  ct <- ch$ct; cor_dx <- ch$cor_dx; cor_sx <- ch$cor_sx; dc <- ch$dc; rho_used <- ch$rho
  rm(ch); gc(FALSE)
  fwrite(dc, file.path(tab, "TableS93_field_s07_decontx_per_cell.csv"))
  sum_ct <- dc[celltype %in% c("Fibroblast", "Keratinocyte"),
               .(mean_contamination = mean(contamination), n = .N), by = .(celltype, group)]
  fwrite(sum_ct, file.path(tab, "TableS93_field_s07_contamination.csv"))
  say("contamination (cache-loaded):\n", paste(capture.output(print(sum_ct)), collapse = "\n"), sep = "")
  say("SoupX rho (cache):", round(rho_used, 4))
} else {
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
  rm(lmat); gc(FALSE)
  say("DecontX on ", ncol(cnt), " cells (maxIter=300)")
  z <- decontX::decontX(x = cnt, z = ct, maxIter = 300L, verbose = FALSE)
  cor_dx <- z$decontXcounts
  cor_dx@x <- round(cor_dx@x); dimnames(cor_dx) <- dimnames(cnt)
  dc <- data.table(library = sub("_.*$", "", colnames(cnt)), biopsy = biop,
                   patient = patv, celltype = ct, group = grp,
                   contamination = as.numeric(z$contamination))
  fwrite(dc, file.path(tab, "TableS93_field_s07_decontx_per_cell.csv"))
  sum_ct <- dc[celltype %in% c("Fibroblast", "Keratinocyte"),
               .(mean_contamination = mean(contamination), n = .N), by = .(celltype, group)]
  fwrite(sum_ct, file.path(tab, "TableS93_field_s07_contamination.csv"))
  say("contamination:\n", paste(capture.output(print(sum_ct)), collapse = "\n"), sep = "")
  rm(z); gc(FALSE)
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
  say("saving corrected-chain cache (DecontX+SoupX are skipped on reruns)")
  saveRDS(list(ct = ct, cor_dx = cor_dx, cor_sx = cor_sx, dc = dc, rho = rho_used), CACHE)
  gc(FALSE)
}

## ---- patient x group aggregated DE (v2.1 design) -----------------------------
# Units = patient x group (sum of the patient's capped libraries within group).
# Les vs Nonles: paired ~patient+group over patients contributing both types.
# Les vs Control: between-subject ~group, excluding the 3 mixed-subject
# patients (6726/6788/7824) who contributed both a Les and a Control biopsy.
de_one <- function(mat, ctname, contrast) {
  idx <- which(ct == ctname)
  if (length(idx) < 12) return(NULL)
  ug <- paste0(patv[idx], "@@", grp[idx])
  ukeys <- sort(unique(ug))
  B <- Matrix::sparseMatrix(i = seq_along(ug), j = match(ug, ukeys),
                            x = 1, dims = c(length(ug), length(ukeys)))
  mm <- as.matrix(mat[, idx, drop = FALSE] %*% B)
  colnames(mm) <- ukeys
  mm <- mm[Matrix::rowSums(mm) >= 10, , drop = FALSE]
  u_pat <- sub("@@.*$", "", colnames(mm))
  u_grp <- sub("^.*@@", "", colnames(mm))
  if (contrast[3] == "Nonles") {
    tb <- table(u_pat, u_grp)
    both <- rownames(tb)[tb[, "Les"] > 0 & tb[, "Nonles"] > 0]
    # FIX(2026-12-10): also drop Control units of mixed-subject patients --
    # they entered the unit set and produced NA in factor(levels=c("Nonles","Les"))
    keep_u <- (u_pat %in% both) & (u_grp %in% c("Les", "Nonles"))
    mm <- mm[, keep_u, drop = FALSE]; u_pat <- u_pat[keep_u]; u_grp <- u_grp[keep_u]
    dd <- data.frame(group = factor(u_grp, levels = c("Nonles", "Les")), patient = factor(u_pat))
    if (nlevels(dd$patient) < 5 || length(unique(dd$group)) < 2) return(NULL)
    say("    paired units=", ncol(mm), " patients=", nlevels(dd$patient),
        " resid.df=", nrow(dd) - nlevels(dd$patient) - 1, sep = "")
    dds <- DESeqDataSetFromMatrix(round(mm), dd, design = ~ patient + group)
    dds <- suppressWarnings(suppressMessages(DESeq(dds, quiet = TRUE)))
    rr <- suppressMessages(results(dds, contrast = c("group", "Les", "Nonles")))
  } else {
    tb <- table(u_pat, u_grp)
    mixed <- rownames(tb)[tb[, "Les"] > 0 & tb[, "Control"] > 0]
    keep_u <- !(u_pat %in% mixed) & u_grp %in% c("Control", "Les")
    mm <- mm[, keep_u, drop = FALSE]
    u_grp <- u_grp[keep_u]
    dd <- data.frame(group = factor(u_grp, levels = c("Control", "Les")))
    if (min(table(dd$group)) < 3) return(NULL)
    say("    between-subject units=", ncol(mm), " (mixed-subject patients excluded: ",
        if (length(mixed)) paste(mixed, collapse = ",") else "none", ")", sep = "")
    dds <- DESeqDataSetFromMatrix(round(mm), dd, design = ~ group)
    dds <- suppressWarnings(suppressMessages(DESeq(dds, quiet = TRUE)))
    rr <- suppressMessages(results(dds, contrast = c("group", "Les", "Control")))
  }
  data.frame(gene = rownames(rr), lfc = as.numeric(rr$log2FoldChange),
             padj = as.numeric(rr$padj))
}
gate_genes <- c("APOD", "LYZ", "TNFSF12", "TNFRSF12A")
UNIT_NOTE <- "patient x group aggregated units; Les-vs-Nonles paired ~patient+group (30 paired patients); Les-vs-Control between-subject ~group with 3 mixed-subject patients excluded"
rows <- list()
for (ctname in c("Keratinocyte", "Fibroblast")) {
  for (con in list(c("group", "Les", "Control"), c("group", "Les", "Nonles"))) {
    a <- de_one(cnt, ctname, con); b1 <- de_one(cor_dx, ctname, con); b2 <- de_one(cor_sx, ctname, con)
    if (is.null(a) || is.null(b1) || is.null(b2)) { say("  ", ctname, " ", con[2], "vs", con[3], ": skipped"); next }
    sig <- a[!is.na(a$padj) & a$padj < 0.05, ]
    say("  ", ctname, " [", con[2], " vs ", con[3], "] raw-sig=", nrow(sig), sep = "")
    m1 <- setNames(b1$padj, b1$gene); m2 <- setNames(b2$padj, b2$gene)
    l1 <- setNames(b1$lfc, b1$gene); l2 <- setNames(b2$lfc, b2$gene)
    for (g in gate_genes) {
      r <- sig[sig$gene == g, ]
      tagC <- paste0(con[2], "_vs_", con[3])
      if (!nrow(r)) {
        rows[[length(rows) + 1]] <- data.table(claimed_gene = g, our_celltype = ctname,
          contrast = tagC, analysis_unit = "patient_x_group",
          raw_lfc = if (g %in% a$gene) round(a$lfc[a$gene == g], 3) else NA,
          raw_padj = if (g %in% a$gene) signif(a$padj[a$gene == g], 3) else NA,
          raw_significant = FALSE, decontx_padj = NA, soupx_padj = NA, CCS = NA,
          gate_class = "not-reproducible-at-step-0",
          note = paste0("not raw-significant (", UNIT_NOTE, "; cap 1,500/library disclosed)"))
        next
      }
      p1 <- m1[g]; p2 <- m2[g]
      ccs <- sum(c(!is.na(p1) && p1 < 0.05, !is.na(p2) && p2 < 0.05)) / 2
      gc <- if (ccs == 1) "robust" else if (ccs == 0.5) "tool-specific" else "erased"
      rows[[length(rows) + 1]] <- data.table(claimed_gene = g, our_celltype = ctname,
        contrast = tagC, analysis_unit = "patient_x_group",
        raw_lfc = round(r$lfc, 3), raw_padj = signif(r$padj, 3),
        raw_significant = TRUE, decontx_padj = signif(p1, 3), soupx_padj = signif(p2, 3),
        CCS = ccs, gate_class = gc,
        note = paste0("lfc DecontX=", round(l1[g], 2), " SoupX=", round(l2[g], 2),
                      "; rho=", round(rho_used, 3), "; ", UNIT_NOTE,
                      "; cap 1,500/library disclosed"))
    }
  }
}
out <- rbindlist(rows, fill = TRUE)
fwrite(out, file.path(tab, "TableS93_field_s07_gse328048_gate.csv"))
say("gate table:\n", paste(capture.output(print(out)), collapse = "\n"), sep = "")

## ---- patient-level LYZ ambient probe ----------------------------------------
fib_i <- which(ct == "Fibroblast")
ker_i <- which(ct == "Keratinocyte")
# FIX(2026-12-10): one row per SUBJECT -- immune fraction over all of the
# subject's cells (the previous by=.(patient, group) split duplicated subjects
# and inflated the probe n to patient-x-group rows).
imm_frac_pat <- dc[, .(imm = sum(celltype == "Immune"), tot = .N),
                   by = patient][, imm_frac := imm / tot][]
probe_rows <- list()
for (spec in list(list("Fibroblast", fib_i, "fib_lyz_mean"),
                  list("Keratinocyte", ker_i, "ker_lyz_mean"))) {
  ctname <- spec[[1]]; ids <- spec[[2]]; colnm <- spec[[3]]
  if (length(ids) < 50 || !"LYZ" %in% all_genes) next
  lyz_cell <- as.numeric(log1p(cnt["LYZ", ids]))
  pt_ct <- patv[ids]
  agg <- data.table(patient = pt_ct, lyz = lyz_cell)[, .(lyz_mean = mean(lyz), n_ct = .N), by = patient]
  m <- merge(agg, imm_frac_pat, by = "patient")
  sp <- suppressWarnings(cor.test(m$lyz_mean, m$imm_frac, method = "spearman"))
  probe_rows[[length(probe_rows) + 1]] <- data.table(
    celltype = ctname, unit = "patient", n = nrow(m),
    spearman_rho = unname(round(sp$estimate, 3)), p_value = signif(sp$p.value, 3),
    column = colnm,
    note = "patient-level mean per-cell log1p LYZ vs patient immune fraction (cell-weighted); Spearman")
}
outp <- rbindlist(probe_rows, fill = TRUE)
fwrite(outp, file.path(tab, "TableS96c_field_s07_lyz_probe_patient.csv"))
say("patient-level probe:\n", paste(capture.output(print(outp)), collapse = "\n"), sep = "")
say("DONE")
