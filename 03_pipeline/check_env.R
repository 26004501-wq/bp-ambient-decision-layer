# Check locally available R packages required by the BP scRNA-seq pipeline.
required <- c(
  "Seurat", "SeuratObject", "harmony", "dplyr", "ggplot2", "patchwork",
  "cowplot", "data.table", "readr", "tibble", "tidyr", "matrixStats",
  "clusterProfiler", "org.Hs.eg.db", "ReactomePA", "GSVA", "monocle3",
  "CellChat", "SingleR", "celldex", "SeuratDisk", "hdf5r", "WGCNA",
  "MIME", "NicheNet", "scCustomize", "SCP", "future", "ggpubr", "ComplexHeatmap"
)
installed <- rownames(installed.packages())
cat("R version:", R.version.string, "\n")
cat("Installed packages total:", length(installed), "\n\n")
cat("package\tstatus\tversion\n")
for (p in required) {
  if (p %in% installed) {
    cat(p, "\tOK\t", as.character(packageVersion(p)), "\n", sep = "")
  } else {
    cat(p, "\tMISSING\t-\n", sep = "")
  }
}
