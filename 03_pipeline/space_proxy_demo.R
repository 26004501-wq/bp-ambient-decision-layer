# Cross-platform spot-level ambient proxy demonstration (2026-12-17).
#
# Scope and honesty notes (keep in the manuscript text):
#  * GSE334710 is scleroderma skin Visium (a_SSc + 3 LS), i.e. a DIFFERENT
#    disease from the six audited cohorts. This is a METHOD demonstration of
#    the keratin/myeloid ambient proxies at spot level, NOT an orthogonal
#    validation of any audited claim.
#  * Visium spots are mixtures; "dominant lineage" is an argmax over marker
#    panels, the same coarse-annotation caveat as the scRNA pipeline.
# Outputs: TableS115_space_proxy_demo.csv
suppressPackageStartupMessages({library(Seurat); library(data.table)})
ROOT <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
say <- function(...) cat("[stpx] ", format(Sys.time(), "%H:%M:%S"), " ", ..., "\n", sep = "")

say("loading GSE334710 scleroderma Visium (60 MB)")
o <- readRDS(file.path(ROOT, "02_public_data/novelty_resources/GSE334710_skin_ST_harmony.rds"))
m <- GetAssayData(o, "spatial", "counts")
md <- as.data.frame(o@meta.data)
say("spots:", ncol(m), "genes:", nrow(m))

ker <- intersect(c("KRT1","KRT5","KRT10","KRT14","KRT6A","KRT16"), rownames(m))
fib <- intersect(c("COL1A1","COL1A2","DPT","LUM"), rownames(m))
imm <- intersect(c("PTPRC","CD3D","CD3E","CD68","MS4A1"), rownames(m))
end <- intersect(c("PECAM1","VWF","CDH5"), rownames(m))
mye <- intersect(c("S100A8","S100A9","LYZ","FCN1","VCAN","CD68","PTPRC","CD14"), rownames(m))
say("panel sizes: ker=", length(ker), " fib=", length(fib), " imm=", length(imm),
    " end=", length(end), " mye=", length(mye))

ps <- function(genes) as.numeric(Matrix::colSums(m[genes, , drop = FALSE]))
K <- ps(ker); F <- ps(fib); I <- ps(imm); E <- ps(end); MY <- ps(mye)
dom <- ifelse(K >= pmax(F, I, E), "keratinocyte",
       ifelse(F >= pmax(I, E), "fibroblast",
       ifelse(I >= E, "immune", "endothelial")))
nK <- ps(ker) > 0
nMY <- ps(mye) > 0
leaky <- nK & dom != "keratinocyte"
mye_spill <- nMY & dom != "immune"

res <- data.table(slice = md$orig.ident, dom = dom,
                  ker_pos = nK, ker_leaky = leaky,
                  mye_pos = nMY, mye_spill = mye_spill, ker_umi = K)

summarise <- function(d) data.table(
  n_spots = d[, .N],
  keratin_dominant_pct = round(100 * mean(d$dom == "keratinocyte"), 1),
  fibroblast_dominant_pct = round(100 * mean(d$dom == "fibroblast"), 1),
  immune_dominant_pct = round(100 * mean(d$dom == "immune"), 1),
  endothelial_dominant_pct = round(100 * mean(d$dom == "endothelial"), 1),
  keratin_positive_pct = round(100 * mean(d$ker_pos), 1),
  keratin_leaky_nonker_pct = round(100 * mean(d$ker_leaky), 1),
  median_keratin_umi_leaky = if (any(d$ker_leaky)) round(median(d$ker_umi[d$ker_leaky]), 1) else NA_real_,
  myeloid_positive_pct = round(100 * mean(d$mye_pos), 1),
  myeloid_in_nonimmune_pct = round(100 * mean(d$mye_spill), 1)
)

out <- rbind(res[, summarise(.SD), by = slice],
             cbind(data.table(slice = "ALL"), summarise(res)))
fwrite(out, file.path(ROOT, "05_report/tables/TableS115_space_proxy_demo.csv"))
say("DONE")
print(out)
