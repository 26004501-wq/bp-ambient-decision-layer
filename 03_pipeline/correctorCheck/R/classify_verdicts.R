# classify_verdicts.R

#' Merge per-gene CCS with effect sizes for reporting
#'
#' Adds the raw log2FC and, where available, per-corrector log2FC columns so the
#' verdict table is self-contained for publication.
#' @param ccs_table output of compute_ccs.
#' @param raw_de    data.frame with columns gene, log2FoldChange, padj (raw arm).
#' @param cor_de    named list of data.frames (gene, log2FoldChange, padj) per corrector.
#' @export
classify_verdicts <- function(ccs_table, raw_de, cor_de) {
  out <- merge(ccs_table, raw_de[, c("gene", "log2FoldChange", "padj")],
               by = "gene", suffixes = c("", "_raw"))
  for (nm in names(cor_de)) {
    d <- cor_de[[nm]][, c("gene", "log2FoldChange", "padj")]
    names(d) <- c("gene", paste0("lfc_", nm), paste0("padj_", nm))
    out <- merge(out, d, by = "gene", all.x = TRUE)
  }
  out[order(-out$CCS, out$gene), ]
}
