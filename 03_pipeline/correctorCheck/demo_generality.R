# Generality demo: correctorCheck accepts ANY named list of BH-adjusted p-value
# vectors from arbitrary corrector arms (e.g. exported from different tools or
# cohorts). Below, three arms with different gene universes.
suppressPackageStartupMessages(library(data.table))
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
src <- file.path(root, "03_pipeline/correctorCheck/R")
for (f in list.files(src, pattern = "\\.R$", full.names = TRUE)) source(f)
tab <- file.path(root, "05_report/tables")
read_arm <- function(f) { d <- fread(f); setNames(d$padj, d$gene) }
raw <- read_arm(file.path(tab, "ccs_input_Keratinocyte1_raw.csv"))
# generality: arms may come from different tools / cohorts / parameterisations
arms <- list(
  DecontX = read_arm(file.path(tab, "ccs_input_Keratinocyte1_DecontX.csv")),
  SoupX = read_arm(file.path(tab, "ccs_input_Keratinocyte1_SoupX.csv")),
  DecontX_full_cohort = read_arm(file.path(tab, "ccs_input_Fibroblast1_DecontX.csv")))
ccs <- compute_ccs(raw, arms)
cat("generality demo (3 arms incl. cross-cohort arm):\n")
print(table(ccs$verdict))
