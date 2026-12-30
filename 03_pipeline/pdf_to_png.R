suppressPackageStartupMessages(library(magick))
fig_dir <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project/05_report/figures"
pdfs <- c("Fig4b_DE_heatmap.pdf", "Fig4C_module_scores.pdf",
          "Fig6_cellchat_circle_blister.pdf", "Fig6_cellchat_circle_BPskin.pdf",
          "Fig5_GSVA.pdf", "Fig1_umap.pdf", "Fig2_composition.pdf", "Fig3_markers.pdf")
for (f in pdfs) {
  p <- file.path(fig_dir, f)
  if (!file.exists(p)) { cat("missing", f, "\n"); next }
  img <- image_read_pdf(p, density = 300, pages = 1)
  out <- file.path(fig_dir, sub("\\.pdf$", ".png", f))
  image_write(img, out, format = "png")
  cat("converted", out, "\n")
}
