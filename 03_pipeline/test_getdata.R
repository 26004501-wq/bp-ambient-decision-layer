library(Seurat)
p <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project/04_results/partial_test/results/seurat_final.rds"
o <- readRDS(p)
cat("layers:", paste(Layers(o[["RNA"]]), collapse = ","), "\n")
for (fn in list(
  function() Seurat::GetAssayData(o, assay = "RNA", layer = "counts"),
  function() SeuratObject::LayerData(o[["RNA"]], layer = "counts"),
  function() o[["RNA"]]$counts
)) {
  tryCatch({ x <- fn(); cat("OK dim:", nrow(x), ncol(x), "\n") },
           error = function(e) cat("ERR:", conditionMessage(e), "\n"))
}
