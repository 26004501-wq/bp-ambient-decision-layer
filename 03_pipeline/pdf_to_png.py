from pathlib import Path
import pymupdf

fig_dir = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project/05_report/figures")
pdfs = [
    "Fig4b_DE_heatmap.pdf",
    "Fig4C_module_scores.pdf",
    "Fig6_cellchat_circle_blister.pdf",
    "Fig6_cellchat_circle_BPskin.pdf",
    "Fig5_GSVA.pdf",
    "Fig1_umap.pdf",
    "Fig2_composition.pdf",
    "Fig3_markers.pdf",
]
for f in pdfs:
    p = fig_dir / f
    if not p.exists():
        print("missing", f)
        continue
    doc = pymupdf.open(p)
    if doc.page_count == 0:
        print("skip empty", f)
        continue
    page = doc[0]
    pix = page.get_pixmap(dpi=300)
    out = fig_dir / (p.stem + ".png")
    pix.save(out)
    print("converted", out.name, pix.width, "x", pix.height)
