# CCS gene-feature analysis: are tool-specific verdicts the small-effect genes?
# Compares |log2FC| of raw-significant genes across CCS verdict classes
# (robust / tool-specific / erased) in each cohort x cell type.
# Output: TableS63_ccs_gene_features.csv
suppressPackageStartupMessages({library(data.table); library(stats)})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab <- file.path(root, "05_report/tables")
say <- function(..., sep = " ") cat("[feat]", format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = sep)

ccs <- fread(file.path(tab, "TableS61_ccs_per_gene.csv"))
# attach raw |lfc| per gene from the raw-arm inputs
inp <- rbindlist(list(
  ccs[cohort == "BP_pilot" & celltype == "Keratinocyte1",
      .(gene, lfc = NA, f = file.path(tab, "ccs_input_Keratinocyte1_raw.csv"))],
  ccs[cohort == "BP_pilot" & celltype == "Fibroblast1",
      .(gene, lfc = NA, f = file.path(tab, "ccs_input_Fibroblast1_raw.csv"))],
  ccs[cohort == "AD_GSE153760" & celltype == "keratinocyte",
      .(gene, lfc = NA, f = file.path(tab, "ccs_input_AD_keratinocyte_raw.csv"))],
  ccs[cohort == "AD_GSE153760" & celltype == "fibroblast",
      .(gene, lfc = NA, f = file.path(tab, "ccs_input_AD_fibroblast_raw.csv"))]))
inp <- inp[, .SD[1], by = .(cohort = ccs$cohort, celltype = ccs$celltype, gene)]
rows <- list()
for (i in seq_len(nrow(inp))) {
  f <- inp$f[i]
  if (!file.exists(f)) next
  d <- fread(f)
  g <- inp$gene[i]
  lfc_col <- if ("lfc" %in% names(d)) "lfc" else "log2FoldChange"
  r <- d[match(g, d$gene)]
  rows[[length(rows) + 1]] <- data.table(cohort = inp$cohort[i], celltype = inp$celltype[i],
                                         gene = g, abs_lfc_raw = abs(r[[lfc_col]]))
}
feat <- cbind(ccs, do.call(rbind, rows)[, .(abs_lfc_raw)])
feat[, abs_lfc_raw := round(abs_lfc_raw, 4)]

sm <- feat[, .(n = .N, median_abs_lfc = round(median(abs_lfc_raw), 3),
               q25 = round(quantile(abs_lfc_raw, 0.25), 3),
               q75 = round(quantile(abs_lfc_raw, 0.75), 3)),
           by = .(cohort, celltype, verdict)]
fwrite(sm, file.path(tab, "TableS63_ccs_gene_features.csv"))
# Wilcoxon: tool-specific vs robust |lfc| (per cohort x celltype with n>=10 both)
tests <- list()
for (grp in split(feat, paste(feat$cohort, feat$celltype))) {
  v <- split(grp$abs_lfc_raw, grp$verdict)
  if ("robust" %in% names(v) && "tool-specific" %in% names(v) &&
      length(v[["robust"]]) >= 10 && length(v[["tool-specific"]]) >= 10) {
    w <- suppressWarnings(wilcox.test(v[["tool-specific"]], v[["robust"]]))
    tests[[length(tests) + 1]] <- data.table(
      cohort = grp$cohort[1], celltype = grp$celltype[1],
      median_lfc_tool_specific = round(median(v[["tool-specific"]]), 3),
      median_lfc_robust = round(median(v[["robust"]]), 3),
      wilcoxon_p = signif(w$p.value, 3))
  }
}
tt <- rbindlist(tests)
fwrite(tt, file.path(tab, "TableS63b_ccs_lfc_tests.csv"))
say("summary:\n", paste(capture.output(print(sm)), collapse = "\n"), sep = "")
say("tests:\n", paste(capture.output(print(tt)), collapse = "\n"), sep = "")
say("DONE")
