# P0-1 (continuation): finish the full-cohort DE stability step after qc2_full.R
# completed scDblFinder + decontX but failed at the DESeq2 metadata join.
# Inputs: pseudobulk_matrices.rds (pb, pb_dec) + TableS27 cell QC metadata.
# Outputs: TableS28-S30. No expensive computation is repeated.
suppressPackageStartupMessages({library(DESeq2); library(data.table); library(Matrix)})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
qdir <- file.path(root, "04_results/full_cohort/qc2")
tab <- file.path(root, "05_report/tables")
say <- function(..., sep = " ") cat("[qc2_de]", format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = sep)

mats <- readRDS(file.path(qdir, "pseudobulk_matrices.rds"))
pb <- mats$pb; pb_dec <- mats$pb_dec; rm(mats); gc(FALSE)
qm <- fread(file.path(tab, "TableS27_cell_metadata_qc_full.csv"))
ctypes <- c("Keratinocyte", "Fibroblast")   # full-cohort object uses unsuffixed labels

# Build pd directly from cell metadata (unique sample x celltype), avoiding the
# failed meta$sample_id join in the original script.
pd <- unique(qm[, .(sample_id, patient_id, group, compartment, celltype)])
pd <- pd[compartment == "skin" & celltype %in% ctypes & group %in% c("BP", "HC")]
pd$key <- paste(pd$sample_id, pd$celltype, sep = "|")
say("pd rows=", nrow(pd), " BP skin=", sum(pd$group == "BP" & pd$celltype == "Fibroblast1"),
    " HC skin=", sum(pd$group == "HC" & pd$celltype == "Fibroblast1"), sep = "")

run_de <- function(m) {
  out <- list()
  for (ct in ctypes) {
    d <- pd[celltype == ct]
    keys <- d$key
    if (length(keys) < 4) next
    mm <- as.matrix(m[, keys, drop = FALSE])
    mm <- mm[Matrix::rowSums(mm) > 0, , drop = FALSE]
    dd <- data.frame(group = factor(d$group, levels = c("HC", "BP")))
    dds <- DESeqDataSetFromMatrix(round(mm), dd, design = ~ group)
    dds <- suppressWarnings(suppressMessages(DESeq(dds, quiet = TRUE)))
    rr <- suppressMessages(results(dds, contrast = c("group", "BP", "HC")))
    out[[ct]] <- data.frame(gene = rownames(rr), celltype = ct,
                            log2FoldChange = as.numeric(rr$log2FoldChange),
                            padj = as.numeric(rr$padj),
                            pvalue = as.numeric(rr$pvalue))
  }
  do.call(rbind, out)
}
say("DESeq2 raw")
d_raw <- run_de(pb)
say("DESeq2 corrected")
d_dec <- run_de(pb_dec)
fwrite(as.data.frame(d_raw), file.path(tab, "TableS28_DE_raw_full.csv"))
fwrite(as.data.frame(d_dec), file.path(tab, "TableS29_DE_decont_full.csv"))

cmp <- merge(d_raw[, c("gene", "celltype", "log2FoldChange")],
             d_dec[, c("gene", "celltype", "log2FoldChange")],
             by = c("gene", "celltype"), suffixes = c("_raw", "_dec"))
rho <- do.call(rbind, lapply(split(cmp, cmp$celltype), function(d) data.frame(
  celltype = d$celltype[1], n_genes = nrow(d),
  spearman_rho = cor(d$log2FoldChange_raw, d$log2FoldChange_dec,
                     method = "spearman", use = "complete.obs"))))
sg <- merge(d_raw[, c("gene", "celltype", "padj")],
            d_dec[, c("gene", "celltype", "padj")],
            by = c("gene", "celltype"), suffixes = c("_raw", "_dec"))
sg <- sg[!is.na(sg$padj_raw) & sg$padj_raw < 0.05, ]
sg$still <- !is.na(sg$padj_dec) & sg$padj_dec < 0.05
ret <- data.table::setDT(sg)[, .(n_sig_raw = .N, n_still_sig = sum(still),
              frac_still_sig = mean(still)), by = celltype]
stab <- merge(as.data.frame(rho), as.data.frame(ret), by = "celltype")
fwrite(stab, file.path(tab, "TableS30_DE_stability_full.csv"))
say("stability:\n", paste(capture.output(print(stab)), collapse = "\n"), sep = "")

# also persist a compact summary rds for downstream scripts
saveRDS(list(stability = stab, de_raw = d_raw, de_dec = d_dec),
        file.path(qdir, "qc2_full_summary.rds"))
say("DONE")
