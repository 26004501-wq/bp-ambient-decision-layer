# CCS summary across cohorts using the correctorCheck package.
# Cohort 1: BP pilot (36,191 cells) - DecontX + SoupX arms (ccs_input_* files)
# Cohort 2: AD GSE153760 (raw 10x MEX) - DecontX + SoupX arms (ccs_input_AD_* files)
# Output: TableS60_ccs_summary.csv (cohort x celltype verdict counts)
#         TableS61_ccs_per_gene_key.csv (key-gene detail across cohorts)
suppressPackageStartupMessages({library(data.table)})
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab <- file.path(root, "05_report/tables")
src <- file.path(root, "03_pipeline/correctorCheck/R")
for (f in list.files(src, pattern = "\\.R$", full.names = TRUE)) source(f)
say <- function(..., sep = " ") cat("[ccs]", format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = sep)

read_arm <- function(f) {
  d <- fread(f)
  setNames(d$padj, d$gene)
}
run_pair <- function(raw_f, dx_f, sx_f, cohort, celltype) {
  raw <- read_arm(file.path(tab, raw_f))
  arms <- list(DecontX = read_arm(file.path(tab, dx_f)),
               SoupX = read_arm(file.path(tab, sx_f)))
  ccs <- compute_ccs(raw, arms)
  out <- cbind(data.table(cohort = cohort, celltype = celltype), ccs)
  say(cohort, "/", celltype, ": n=", nrow(ccs), " robust=", sum(ccs$verdict == "robust"),
      " tool-specific=", sum(ccs$verdict == "tool-specific"),
      " erased=", sum(ccs$verdict == "erased"), sep = "")
  out
}

rows <- list()
for (ct in c("Keratinocyte1", "Fibroblast1")) {
  rows[[length(rows) + 1]] <- run_pair(
    sprintf("ccs_input_%s_raw.csv", ct), sprintf("ccs_input_%s_DecontX.csv", ct),
    sprintf("ccs_input_%s_SoupX.csv", ct), cohort = "BP_pilot", celltype = ct)
}
for (ct in c("keratinocyte", "fibroblast")) {
  f_raw <- sprintf("ccs_input_PSO_%s_raw.csv", ct)
  if (file.exists(file.path(tab, f_raw))) {
    rows[[length(rows) + 1]] <- run_pair(
      f_raw, sprintf("ccs_input_PSO_%s_DecontX.csv", ct),
      sprintf("ccs_input_PSO_%s_SoupX.csv", ct), cohort = "PSO_GSE162183", celltype = ct)
  }
  f_raw <- sprintf("ccs_input_AD_%s_raw.csv", ct)
  if (file.exists(file.path(tab, f_raw))) {
    rows[[length(rows) + 1]] <- run_pair(
      f_raw, sprintf("ccs_input_AD_%s_DecontX.csv", ct),
      sprintf("ccs_input_AD_%s_SoupX.csv", ct), cohort = "AD_GSE153760", celltype = ct)
  } else {
    say("AD ", ct, " inputs not ready yet - skipped", sep = "")
  }
}
all <- rbindlist(rows)
fwrite(all, file.path(tab, "TableS61_ccs_per_gene.csv"))

summ <- all[, .(cohort, celltype, verdict)][,
  .(n_genes = .N), by = .(cohort, celltype, verdict)]
fwrite(summ, file.path(tab, "TableS60_ccs_summary.csv"))

# key-gene detail across cohorts
KEY <- c("CCL26", "TNC", "CCL13", "IFI27", "S100A8", "S100A9", "CXCL8", "IL1RN")
kd <- all[gene %in% KEY]
fwrite(kd, file.path(tab, "TableS61b_ccs_key_genes.csv"))
say("key-gene rows:", nrow(kd), sep = " ")
print(summ[order(cohort, celltype, verdict)])
say("DONE")
