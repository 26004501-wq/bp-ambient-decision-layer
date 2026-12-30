# P3-D input: per-claim-gene membership in DoRothEA regulons (A/B confidence)
# and PROGENy pathways, plus whether the gene is itself a TF in DoRothEA.
suppressPackageStartupMessages({ library(data.table); library(decoupleR) })
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab  <- file.path(root, "05_report/tables")
s85  <- fread(file.path(tab, "TableS85_field_reanalysis_gene_verdicts.csv"))
is_gene <- function(x) grepl("^[A-Za-z0-9][A-Za-z0-9-]*$", x) &
  !grepl("set|genes|panel|MHC|ISG|chemokine", x, ignore.case = TRUE)
genes <- unique(s85[is_gene(claimed_gene)]$claimed_gene)

progeny  <- as.data.table(get_progeny(organism = "human", top = 500))
setnames(progeny, c("source","target","weight","p_value"))
dorothea <- as.data.table(get_dorothea(organism = "human"))
dorothea <- dorothea[confidence %in% c("A","B")]

rows <- list()
for (g in genes) {
  tf <- sort(unique(dorothea[target == g]$source))
  pw <- sort(unique(progeny[target == g]$source))
  is_tf <- g %in% dorothea$source
  rows[[length(rows)+1]] <- data.table(
    gene = g,
    is_dorothea_tf = is_tf,
    n_tf_regulons = length(tf),
    tf_targets = paste(head(tf, 12), collapse = ";"),
    n_pathways = length(pw),
    pathways = paste(pw, collapse = ";"))
}
out <- rbindlist(rows, fill = TRUE)
fwrite(out, file.path(tab, "TableS107_claim_network_membership.csv"))
cat("[netmem] rows:", nrow(out), "| genes with >=1 TF regulon:", sum(out$n_tf_regulons > 0),
    "| with >=1 pathway:", sum(out$n_pathways > 0), "| TFs themselves:", sum(out$is_dorothea_tf), "\n")
print(out[order(-n_tf_regulons)][1:10, .(gene, is_dorothea_tf, n_tf_regulons, n_pathways)])
