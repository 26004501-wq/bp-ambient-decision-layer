suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(org.Hs.eg.db); library(AnnotationDbi)
})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
bulk_dir <- file.path(root, "02_public_data/bulk")
tab_dir <- file.path(root, "05_report/tables")
fig_dir <- file.path(root, "05_report/figures")
files <- list.files(bulk_dir, pattern = "genes.results.gz", full.names = TRUE)

read_tpm <- function(f) {
  d <- fread(f, sep = "\t", select = c("gene_id", "TPM"))
  setnames(d, "TPM", basename(f))
  d
}
bulk <- Reduce(function(x, y) merge(x, y, by = "gene_id", all = TRUE), lapply(files, read_tpm))
bulk <- as.data.frame(bulk)
rownames(bulk) <- bulk$gene_id
bulk$gene_id <- NULL
base_ids <- sub("\\..*$", "", rownames(bulk))

symbols <- c("CXCL16", "IL24", "TGFB1", "IL6", "MMP9", "CCL26", "AREG", "EGFR",
             "IL13RA1", "S100A8", "S100A9", "KRT6A", "KRT16", "CLDN10", "CCL13", "OSM", "IL22RA1")
eg <- mapIds(org.Hs.eg.db, keys = symbols, column = "ENSEMBL", keytype = "SYMBOL", multiVals = "first")
eg <- eg[!is.na(eg)]
bp_cols <- grep("NabBP", colnames(bulk), value = TRUE)
hc_cols <- grep("NabC", colnames(bulk), value = TRUE)
res <- do.call(rbind, lapply(names(eg), function(sym) {
  gid <- eg[[sym]]
  idx <- which(base_ids == gid)[1]
  if (is.na(idx)) return(NULL)
  bp <- log2(as.numeric(bulk[idx, bp_cols]) + 1)
  hc <- log2(as.numeric(bulk[idx, hc_cols]) + 1)
  data.frame(gene = sym, mean_BP = mean(bp), mean_HC = mean(hc),
             log2FC = mean(bp) - mean(hc), p = t.test(bp, hc)$p.value)
}))
res <- res[order(res$log2FC, decreasing = TRUE), ]
fwrite(res, file.path(tab_dir, "TableS7_bulk_GSE280619.csv"))
p <- ggplot(res, aes(x = reorder(gene, log2FC), y = log2FC)) +
  geom_col(fill = "#4EB3D3") + coord_flip() + theme_bw() +
  labs(x = "", y = "log2FC (BP-IgG vs control IgG)",
       title = "GSE280619 primary keratinocytes (n=4 vs 4)")
ggsave(file.path(fig_dir, "Fig8_bulk_validation.png"), p, width = 8, height = 5.5, dpi = 300)
ggsave(file.path(fig_dir, "Fig8_bulk_validation.pdf"), p, width = 8, height = 5.5)
print(res)
