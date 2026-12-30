# Audit v3 major: the activity layer used decoupleR's online PROGENy/DoRothEA,
# but the resource manifest did not record them (the earlier OmnipathR call
# `import_progeny_pathways` does not exist and silently produced no file).
# Fetch both through decoupleR and write them next to the OmniPath resources
# with per-resource fetch timestamps, so the manifest matches what was used.
suppressPackageStartupMessages({ library(decoupleR); library(data.table) })
out <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project/02_public_data/network_resources"
progeny <- as.data.table(get_progeny(organism = "human", top = 500))
dorothea <- as.data.table(get_dorothea(organism = "human"))
saveRDS(progeny, file.path(out, "progeny_pathways.rds"))
saveRDS(dorothea, file.path(out, "dorothea_regulons_decoupler.rds"))
stamp <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
man <- fread(file.path(out, "resource_manifest.csv"))
man <- man[!resource %in% c("progeny_pathways", "dorothea_regulons_decoupler")]
man <- rbind(man,
  data.table(resource = "progeny_pathways", source = "decoupleR::get_progeny (saezlab/OmniPath)",
             fetched = stamp, n_rows = nrow(progeny), file = "progeny_pathways.rds"),
  data.table(resource = "dorothea_regulons_decoupler", source = "decoupleR::get_dorothea (saezlab/OmniPath)",
             fetched = stamp, n_rows = nrow(dorothea), file = "dorothea_regulons_decoupler.rds"))
fwrite(man, file.path(out, "resource_manifest.csv"))
cat("[res] PROGENy rows:", nrow(progeny), "| DoRothEA rows:", nrow(dorothea),
    "| manifest rows:", nrow(man), "\n")
print(man)
