# P2-9 S06: field reanalysis of Hughes 2020 (GSE150672, PMID 33053333) --
# FULL corrector gate on the psoriasis fibroblast claim.
#
# Claim (Results, PMCID PMC7562821): "Finally, among all 5 psoriasis biopsies,
# we observed a population of pro-inflammatory fibroblasts (fibroblast cluster
# 4) marked by elevated expression of CCL19, TNFSF13B (BAFF), and CXCL12."
# Gate genes: CCL19, TNFSF13B, CXCL12 (fibroblast), plus a biopsy-level
# presence check (the claim states presence in ALL 5 psoriasis biopsies).
#
# Data: GSE150672_Skin_Expression_counts.csv.gz (raw integer counts; verified
# 2026-12-07). Psoriasis = Skin301, Skin304, Array130696, Array230696,
# Array15756, Array25756, Array15851, Array25851 (8 libraries / 6 biopsy-level
# pseudobulk units: Psor3-5 have Array1/Array2 replicate libraries merged at
# pseudobulk? -- no, kept as separate libraries, capped separately; biopsy
# identity preserved for the presence check). Healthy = Normal, NW, NS810.
# Cross-platform note: Seq-Well S3 (skin biopsies) -- the framework applies;
# disclosed in the registry.
#
# Output: TableS91_field_s06_gse150672_gate.csv (+ contamination companions)

suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(decontX); library(SoupX)
  library(DESeq2)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
dir  <- file.path(root, "02_public_data/field_reanalysis")
tab  <- file.path(root, "05_report/tables")
say <- function(..., sep = " ") cat("[s06]", format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = sep)
options(error = function() { traceback(3); quit(status = 1, save = "no") })
set.seed(42)

PSO_KEYS <- c("Skin301", "Skin304", "Array130696", "Array230696",
              "Array15756", "Array25756", "Array15851", "Array25851")
H_KEYS   <- c("Normal", "NW", "NS810")
BIO_MAP <- c(Skin301 = "Psor1", Skin304 = "Psor2", Array130696 = "Psor3",
             Array230696 = "Psor3b", Array15756 = "Psor4", Array25756 = "Psor4b",
             Array15851 = "Psor5", Array25851 = "Psor5b",
             Normal = "HC1", NW = "HC2", NS810 = "HC3")

say("loading skin counts (dense CSV, gz)")
dt <- fread(file.path(dir, "GSE150672_Skin_Expression_counts.csv.gz"), nThread = 4)
genes <- as.character(dt[[1]])
all_cols <- colnames(dt)[-1]
keys <- sub("_[^_]*$", "", all_cols)
sel <- keys %in% c(PSO_KEYS, H_KEYS)
say("selected cells:", sum(sel), "of", length(all_cols))
m <- as.matrix(dt[, c(FALSE, sel), with = FALSE])
storage.mode(m) <- "integer"
m <- Matrix(m, sparse = TRUE); dimnames(m) <- list(genes, all_cols[sel])
rm(dt); gc(FALSE)
bid <- unname(BIO_MAP[keys[sel]])
grp <- ifelse(startsWith(bid, "Psor"), "PSO", "H")
say("cells:", ncol(m), "| PSO:", sum(grp == "PSO"), " H:", sum(grp == "H"))
say("biopsies:", paste(names(table(bid)), table(bid), collapse = ", "))

## ---- QC ----------------------------------------------------------------------
mt <- grepl("^MT-", genes)
umi <- as.numeric(Matrix::colSums(m))
nfeat <- as.numeric(Matrix::colSums(m > 0))
mito <- as.numeric(Matrix::colSums(m[mt, , drop = FALSE])) / pmax(umi, 1)
keep <- nfeat >= 200 & nfeat <= 8000 & umi >= 500 & mito <= 0.20
say("QC pass:", sum(keep), "/", ncol(m))
m <- m[, keep, drop = FALSE]; bid <- bid[keep]; grp <- grp[keep]
set.seed(42)
# FIX(2026-12-10): split by library key (Skin301/Array.../Normal prefix), not by
# unique cell barcode -- the old split(seq_len, colnames(m)) made every group
# size 1 so the 3,000/library cap never applied.
keep2 <- unlist(lapply(split(seq_len(ncol(m)), sub("_[^_]*$", "", colnames(m))),
                       function(x) if (length(x) > 3000) sample(x, 3000) else x))
m <- m[, keep2, drop = FALSE]; bid <- bid[keep2]; grp <- grp[keep2]
say("after cap:", ncol(m), " cells")

## ---- coarse annotation -------------------------------------------------------
lmat <- m; lmat@x <- log1p(lmat@x)
markers <- list(
  Keratinocyte = c("KRT1","KRT5","KRT10","KRT14","KRT6A","KRT16"),
  Fibroblast   = c("COL1A1","COL1A2","DPT","LUM","PDGFRA"),
  Immune       = c("PTPRC","CD3D","CD3E","LYZ","CD68","MS4A1"),
  Endothelial  = c("PECAM1","VWF","CDH5"),
  Melanocyte   = c("MLANA","PMEL","TYRP1","DCT"))
score <- sapply(markers, function(g)
  as.numeric(Matrix::colMeans(lmat[intersect(g, rownames(m)), , drop = FALSE])))
ct <- colnames(score)[max.col(score, ties.method = "first")]
say("annotation:", paste(names(table(ct)), table(ct), collapse = ", "))

## ---- DecontX + SoupX ---------------------------------------------------------
say("DecontX on ", ncol(m), " cells")
z <- decontX::decontX(x = m, z = ct, maxIter = 300L, verbose = FALSE)
cor_dx <- z$decontXcounts
cor_dx@x <- round(cor_dx@x); dimnames(cor_dx) <- dimnames(m)
dc <- data.table(biopsy = bid, celltype = ct, group = grp,
                 contamination = as.numeric(z$contamination))
sum_ct <- dc[celltype %in% c("Fibroblast", "Keratinocyte"),
             .(mean_contamination = mean(contamination), n = .N), by = .(celltype, group)]
fwrite(dc, file.path(tab, "TableS91_field_s06_decontx_per_cell.csv"))
fwrite(sum_ct, file.path(tab, "TableS91_field_s06_contamination.csv"))
say("contamination:\n", paste(capture.output(print(sum_ct)), collapse = "\n"), sep = "")

say("SoupX reduced mode")
sc <- SoupChannel(tod = m, toc = m, calcSoupProfile = FALSE)
tot <- Matrix::rowSums(m); prof <- tot / sum(tot); prof[is.na(prof)] <- 0
sc$soupProfile <- data.frame(est = prof, counts = as.numeric(tot))
sc <- setClusters(sc, ct)
rho_used <- NA_real_
sc <- tryCatch({
  sc2 <- autoEstCont(sc, tfidfMin = 1, soupQuantile = 0.9, doPlot = FALSE, verbose = FALSE)
  rho_used <- suppressWarnings(as.numeric(unlist(sc2$fit$rhoEst))[1]); sc2
}, error = function(e) { say("  autoEstCont failed -> rho=0.05"); rho_used <<- 0.05; setCont(sc, 0.05) })
cor_sx <- adjustCounts(sc, method = "subtraction", roundToInt = TRUE, verbose = 0)
dimnames(cor_sx) <- dimnames(m)
say("SoupX done; rho=", round(rho_used, 4), sep = "")

## ---- pseudobulk DESeq2 (PSO vs H) + per-biopsy presence ----------------------
de_one <- function(mat, ctname) {
  idx <- which(ct == ctname)
  if (length(idx) < 8) return(NULL)
  key <- paste0(bid[idx], "_", grp[idx])
  keys <- sort(unique(key))
  B <- Matrix::sparseMatrix(i = seq_along(key), j = match(key, keys),
                            x = 1, dims = c(length(key), length(keys)))
  mm <- as.matrix(mat[, idx, drop = FALSE] %*% B)
  colnames(mm) <- keys
  mm <- mm[Matrix::rowSums(mm) >= 10, , drop = FALSE]
  dd <- data.frame(group = factor(ifelse(grepl("_PSO$", colnames(mm)), "PSO", "H"),
                                 levels = c("H", "PSO")))
  dds <- DESeqDataSetFromMatrix(round(mm), dd, design = ~ group)
  dds <- suppressWarnings(suppressMessages(DESeq(dds, quiet = TRUE)))
  rr <- suppressMessages(results(dds, contrast = c("group", "PSO", "H")))
  data.frame(gene = rownames(rr), lfc = as.numeric(rr$log2FoldChange),
             padj = as.numeric(rr$padj))
}
gate_genes <- c("CCL19", "TNFSF13B", "CXCL12")
rows <- list()
for (ctname in c("Fibroblast", "Keratinocyte")) {
  a <- de_one(m, ctname); b1 <- de_one(cor_dx, ctname); b2 <- de_one(cor_sx, ctname)
  if (is.null(a) || is.null(b1) || is.null(b2)) { say("  ", ctname, ": skipped"); next }
  sig <- a[!is.na(a$padj) & a$padj < 0.05, ]
  say("  ", ctname, ": raw-sig=", nrow(sig), sep = "")
  m1 <- setNames(b1$padj, b1$gene); m2p <- setNames(b2$padj, b2$gene)
  l1 <- setNames(b1$lfc, b1$gene); l2 <- setNames(b2$lfc, b2$gene)
  # per-biopsy presence in LS fibroblast raw pseudobulk (claim: all 5 biopsies)
  idx <- which(ct == ctname & grp == "PSO")
  if (ctname == "Fibroblast" && length(idx)) {
    key <- paste0(bid[idx]); biops <- sort(unique(key))
    Bp <- Matrix::sparseMatrix(i = seq_along(key), j = match(key, biops),
                               x = 1, dims = c(length(key), length(biops)))
    pbLS <- as.matrix(lmat[intersect(gate_genes, rownames(lmat)), idx, drop = FALSE] %*% Bp)
    colnames(pbLS) <- biops
  }
  for (g in gate_genes) {
    r <- sig[sig$gene == g, ]
    pres <- ""
    if (ctname == "Fibroblast" && exists("pbLS") && g %in% rownames(pbLS)) {
      v <- pbLS[g, ]
      pres <- paste0("; per-biopsy mean(log1p) in LS: ",
                     paste0(names(v), "=", round(v, 2), collapse = ", "),
                     " (present>0 in ", sum(v > 0), "/", length(v), " biopsies)")
    }
    if (!nrow(r)) {
      rows[[length(rows) + 1]] <- data.table(claimed_gene = g, our_celltype = ctname,
        raw_lfc = if (g %in% a$gene) round(a$lfc[a$gene == g], 3) else NA,
        raw_padj = if (g %in% a$gene) signif(a$padj[a$gene == g], 3) else NA,
        raw_significant = FALSE, decontx_padj = NA, soupx_padj = NA, CCS = NA,
        gate_class = "not-reproducible-at-step-0",
        note = paste0("not raw-significant in our pseudobulk DE (PSO vs H)", pres))
      next
    }
    p1 <- m1[g]; p2 <- m2p[g]
    ccs <- sum(c(!is.na(p1) && p1 < 0.05, !is.na(p2) && p2 < 0.05)) / 2
    gc <- if (ccs == 1) "robust" else if (ccs == 0.5) "tool-specific" else "erased"
    rows[[length(rows) + 1]] <- data.table(claimed_gene = g, our_celltype = ctname,
      raw_lfc = round(r$lfc, 3), raw_padj = signif(r$padj, 3), raw_significant = TRUE,
      decontx_padj = signif(p1, 3), soupx_padj = signif(p2, 3), CCS = ccs,
      gate_class = gc,
      note = paste0("lfc DecontX=", round(l1[g], 2), " SoupX=", round(l2[g], 2),
                    "; rho=", round(rho_used, 3), pres))
  }
}
out <- rbindlist(rows, fill = TRUE)
fwrite(out, file.path(tab, "TableS91_field_s06_gse150672_gate.csv"))
say("gate table:\n", paste(capture.output(print(out)), collapse = "\n"), sep = "")
say("DONE")
