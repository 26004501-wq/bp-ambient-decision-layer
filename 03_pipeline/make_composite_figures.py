from pathlib import Path
from PIL import Image, ImageDraw, ImageFont

fig_dir = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project/05_report/figures")
out_dir = fig_dir / "composite"
out_dir.mkdir(exist_ok=True)

try:
    font = ImageFont.truetype("arial.ttf", 36)
except Exception:
    font = ImageFont.load_default()

def load(name):
    p = fig_dir / name
    if not p.exists():
        print("missing", name)
        return None
    return Image.open(p).convert("RGB")

def label(img, text):
    d = ImageDraw.Draw(img)
    d.rectangle([0, 0, 60, 60], fill="#1f6f8b")
    d.text((14, 12), text, fill="white", font=font)
    return img

def stack(panels, out_name, max_width=2200):
    imgs = [i for i in (load(p) for p in panels) if i is not None]
    if not imgs:
        return
    imgs = [label(i.copy(), chr(65 + k)) for k, i in enumerate(imgs)]
    scaled = []
    for im in imgs:
        if im.width > max_width:
            h = int(im.height * max_width / im.width)
            im = im.resize((max_width, h))
        scaled.append(im)
    W = max(i.width for i in scaled)
    H = sum(i.height for i in scaled) + 30 * (len(scaled) - 1)
    canvas = Image.new("RGB", (W, H), "white")
    y = 0
    for im in scaled:
        canvas.paste(im, (0, y))
        y += im.height + 30
    canvas.save(out_dir / out_name, dpi=(300, 300))
    print("saved", out_name, canvas.size)

def grid(panels, out_name, ncols=2, max_cell_w=1100):
    imgs = [i for i in (load(p) for p in panels) if i is not None]
    if not imgs:
        return
    imgs = [label(i.copy(), chr(65 + k)) for k, i in enumerate(imgs)]
    scaled = []
    for im in imgs:
        if im.width > max_cell_w:
            h = int(im.height * max_cell_w / im.width)
            im = im.resize((max_cell_w, h))
        scaled.append(im)
    rows = [scaled[i:i + ncols] for i in range(0, len(scaled), ncols)]
    row_h = [max(i.height for i in r) for r in rows]
    row_w = [sum(i.width for i in r) + 20 * (len(r) - 1) for r in rows]
    W = max(row_w); H = sum(row_h) + 30 * (len(rows) - 1)
    canvas = Image.new("RGB", (W, H), "white")
    y = 0
    for r, h in zip(rows, row_h):
        x = 0
        for im in r:
            canvas.paste(im, (x, y))
            x += im.width + 20
        y += h + 30
    canvas.save(out_dir / out_name, dpi=(300, 300))
    print("saved", out_name, canvas.size)

stack(["Fig0_study_design.png", "Fig1B_QC.png", "Fig1_umap.png", "Fig3_markers.png"],
      "Fig1_overview.png")
stack(["Fig2_composition.png", "Fig2C_composition_forest.png"], "Fig2_composition.png")
stack(["Fig4a_DE_volcano.png", "Fig4b_DE_heatmap.png"], "Fig3_DE.png")
stack(["Fig5_GSVA.png", "Fig4C_module_scores.png", "Fig7_state_scores.png"], "Fig4_pathway_state.png")
stack(["Fig6_cellchat_circle_blister.png", "Fig6_cellchat_circle_BPskin.png",
       "Fig5C_cellchat_pathway_diff.png"], "Fig5_cellchat.png")
grid(["Fig6A_bulk_PCA.png", "Fig6B_bulk_volcano.png",
      "Fig6C_bulk_GO_dotplot.png", "Fig6D_scrna_bulk_corr.png",
      "Fig6D2_corr_strata.png"], "Fig6_bulk.png", ncols=2, max_cell_w=1100)
