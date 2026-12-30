# P3: fetch multi-omics network resources from OmniPath (reachable 2026-12-17).
# Resources: DoRothEA regulons (TF-target), PROGENy pathways, intercellular
# communication (ligand-receptor), PPI (all interactions). Cached as RDS for
# deterministic re-use; every file records source URL + fetch timestamp.
suppressPackageStartupMessages({ library(OmnipathR); library(data.table) })
out <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project/02_public_data/network_resources"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
stamp <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
log <- function(...) cat("[net]", format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = " ")

save_it <- function(obj, name, src) {
  f <- file.path(out, paste0(name, ".rds"))
  saveRDS(obj, f)
  info <- data.frame(resource = name, source = src, fetched = stamp,
                     n_rows = if (is.data.frame(obj)) nrow(obj) else NA,
                     file = basename(f), stringsAsFactors = FALSE)
  log(name, "->", nrow(info), "meta | rows:", info$n_rows)
  info
}

meta <- list()
try({
  doro <- import_dorothea_interactions(organism = "human")
  meta[[length(meta) + 1]] <- save_it(as.data.table(doro), "dorothea_regulons",
    "https://omnipathdb.org/queries/interactions (dorothea)")
}, silent = FALSE)
try({
  prog <- import_progeny_pathways(organism = "human")
  meta[[length(meta) + 1]] <- save_it(as.data.table(prog), "progeny_pathways",
    "https://omnipathdb.org/queries/interactions (progeny)")
}, silent = FALSE)
try({
  ic <- import_intercell_network(organism = "human")
  meta[[length(meta) + 1]] <- save_it(as.data.table(ic), "intercell_lr",
    "https://omnipathdb.org/queries/interactions (intercell)")
}, silent = FALSE)
try({
  ppi <- import_all_interactions(organism = "human")
  meta[[length(meta) + 1]] <- save_it(as.data.table(ppi), "omnipath_ppi",
    "https://omnipathdb.org/queries/interactions (all)")
}, silent = FALSE)

m <- rbindlist(meta, fill = TRUE)
fwrite(m, file.path(out, "resource_manifest.csv"))
log("DONE; manifest rows:", nrow(m))
print(m)
