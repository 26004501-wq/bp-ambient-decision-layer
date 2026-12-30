# Methodology robustness check (2026-12-22): is the DE-stability result an
# artefact of the DESeq2 engine? Re-run the identical skin BP-vs-HC pseudobulk
# design with edgeR quasi-likelihood and limma-voom on the same matrices
# (pb = raw, pb_dec = DecontX), with the same >=10-count filter, and report
# raw-significant counts, DecontX retention and LFC agreement.
# Inputs: 04_results/full_cohort/qc2/pseudobulk_matrices.rds; TableS27; S28/S29
# Outputs: TableS118_de_engine_sensitivity.csv, TableS118b_de_engine_gene_calls.csv
suppressPackageStartupMessages({
  library(edgeR); library(limma); library(data.table); library(Matrix)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
qdir <- file.path(root, "04_results/full_cohort/qc2")
tab  <- file.path(root, "05_report/tables")
say <- function(...) cat("[deeng] ", format(Sys.time(), "%H:%M:%S"), " ", ..., "\n", sep = "")

mats <- readRDS(file.path(qdir, "pseudobulk_matrices.rds"))
pb <- mats$pb; pb_dec <- mats$pb_dec; rm(mats); gc(FALSE)
qm <- fread(file.path(tab, "TableS27_cell_metadata_qc_full.csv"))
ctypes <- c("Keratinocyte", "Fibroblast")

pd_by_ct <- lapply(ctypes, function(ct) {
  d <- unique(qm[compartment == "skin" & celltype == ct, .(sample_id, group)])
  d <- d[group %in% c("BP", "HC")]
  d$key <- paste(d$sample_id, ct, sep = "|")
  d[order(d$group, d$sample_id)]
})
names(pd_by_ct) <- ctypes

prep <- function(m, pd, ct) {
  key <- paste(pd$sample_id, ct, sep = "|")
  mm <- as.matrix(m[, key, drop = FALSE])
  mm <- mm[Matrix::rowSums(mm) >= 10, , drop = FALSE]
  list(mm = round(mm), grp = factor(pd$group, levels = c("HC", "BP")))
}

run_edger <- function(mm, grp) {
  dge <- DGEList(counts = mm)
  dge <- calcNormFactors(dge, method = "TMM")
  design <- model.matrix(~ grp)
  dge <- estimateDisp(dge, design)
  fit <- glmQLFit(dge, design)
  tt <- topTags(glmQLFTest(fit, coef = 2), n = Inf)$table
  data.frame(gene = rownames(tt), logFC = tt$logFC, PValue = tt$PValue,
             FDR = tt$FDR, stringsAsFactors = FALSE)
}
run_voom <- function(mm, grp) {
  dge <- DGEList(counts = mm)
  dge <- calcNormFactors(dge, method = "TMM")
  design <- model.matrix(~ grp)
  v <- voom(dge, design)
  fit <- eBayes(lmFit(v, design))
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
  data.frame(gene = rownames(tt), logFC = tt$logFC, PValue = tt$P.Value,
             FDR = tt$adj.P.Val, stringsAsFactors = FALSE)
}

## DESeq2 reference numbers from the deposited tables -----------------------
run_deseq2_from_files <- function(ct) {
  a <- fread(file.path(tab, "TableS28_DE_raw_full.csv"))[celltype == ct]
  b <- fread(file.path(tab, "TableS29_DE_decont_full.csv"))[celltype == ct]
  sig_raw <- a$gene[!is.na(a$padj) & a$padj < 0.05]
  m <- merge(a[, .(gene, padj_raw = padj)], b[, .(gene, padj_dec = padj)],
             by = "gene", all.x = TRUE)
  setDT(m)
  m[, still := !is.na(padj_dec) & padj_dec < 0.05]
  data.table(engine = "DESeq2", celltype = ct, n_genes = nrow(a),
             n_sig_raw = length(sig_raw),
             n_still_sig = sum(m[gene %in% sig_raw, still]),
             frac_still_sig = mean(m[gene %in% sig_raw, still]))
}

calls <- list()
engine_names <- c("edgeR_QL", "limma_voom")
for (eng in engine_names) {
  for (ct in ctypes) {
    d_raw <- prep(pb, pd_by_ct[[ct]], ct)
    d_dec <- prep(pb_dec, pd_by_ct[[ct]], ct)
    f  <- if (eng == "edgeR_QL") run_edger else run_voom
    r_raw <- f(d_raw$mm, d_raw$grp)
    r_dec <- f(d_dec$mm, d_dec$grp)
    sig_raw <- r_raw$gene[r_raw$FDR < 0.05]
    still <- r_dec$gene[r_dec$FDR < 0.05]
    cat(eng, ct, "sig_raw=", length(sig_raw), "still=", length(intersect(sig_raw, still)),
        "frac=", round(100 * length(intersect(sig_raw, still)) / max(length(sig_raw), 1), 1), "%\n")
    calls[[length(calls) + 1]] <- data.table(
      engine = eng, celltype = ct, gene = r_raw$gene,
      raw_sig = r_raw$gene %in% sig_raw,
      dec_sig = r_raw$gene %in% still)
  }
}
call_dt <- rbindlist(calls, fill = TRUE)

# DESeq2 reference (same protocol, from deposited tables)
you <- run_deseq2_from_files("Keratinocyte")
fi  <- run_deseq2_from_files("Fibroblast")
ref <- rbindlist(list(you, fi))

## summary rows: engines + DESeq2
summ <- list()
for (eng in engine_names) {
  for (ct in ctypes) {
    s <- call_dt[engine == eng & celltype == ct]
    summ[[length(summ) + 1]] <- data.table(
      engine = eng, celltype = ct, n_genes = nrow(s),
      n_sig_raw = sum(s$raw_sig), n_still_sig = sum(s$raw_sig & s$dec_sig),
      frac_still_sig = mean(s$dec_sig[s$raw_sig]),
      rho_lfc_vs_deseq2_raw = NA_real_)
  }
}
summ <- rbindlist(summ)
summ <- rbind(summ, ref[, .(engine, celltype, n_genes, n_sig_raw, n_still_sig, frac_still_sig,
                            rho_lfc_vs_deseq2_raw = NA_real_)], fill = TRUE)

# LFC agreement vs DESeq2 (raw arm) and significance-set Jaccard
for (eng in engine_names) {
  for (ct in ctypes) {
    d_raw <- prep(pb, pd_by_ct[[ct]], ct)
    f <- if (eng == "edgeR_QL") run_edger else run_voom
    lfc_e <- f(d_raw$mm, d_raw$grp)
    a <- fread(file.path(tab, "TableS28_DE_raw_full.csv"))[celltype == ct, .(gene, lfc_d = log2FoldChange, padj = padj)]
    mm <- merge(lfc_e, a, by = "gene")
    rho <- cor(mm$logFC, mm$lfc_d, method = "spearman", use = "complete.obs")
    jac <- {s1 <- lfc_e$gene[lfc_e$FDR < 0.05]; s2 <- a[!is.na(padj) & padj < 0.05, gene];
            length(intersect(s1, s2)) / length(union(s1, s2))}
    summ[engine == eng & celltype == ct, rho_lfc_vs_deseq2_raw := round(rho, 3)]
    summ[engine == eng & celltype == ct, sig_jaccard_vs_deseq2 := round(jac, 3)]
  }
}

fwrite(summ, file.path(tab, "TableS118_de_engine_sensitivity.csv"))
fwrite(call_dt, file.path(tab, "TableS118b_de_engine_gene_calls.csv"))
say("wrote TableS118 / TableS118b")
print(summ)
