from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

root = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project/05_report/figures")
root.mkdir(parents=True, exist_ok=True)

fig, ax = plt.subplots(figsize=(11, 4.2))
ax.set_xlim(0, 11)
ax.set_ylim(0, 4.2)
ax.axis("off")

boxes = [
    (0.3, 1.35, 2.0, 1.35, "HC skin\n(n=3)", "#8DA0CB"),
    (3.0, 1.35, 2.0, 1.35, "BP non-lesional/\nlesional skin (n=4)", "#E78AC3"),
    (5.7, 1.35, 2.0, 1.35, "BP blister fluid\n(n=3)", "#FC8D62"),
    (8.4, 1.35, 2.0, 1.35, "HC PBMC\n(n=3)", "#A6D854"),
]
for x, y, w, h, label, color in boxes:
    patch = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.08,rounding_size=0.12",
                           linewidth=1.4, edgecolor="#333333", facecolor=color, alpha=0.85)
    ax.add_patch(patch)
    ax.text(x + w / 2, y + h / 2, label, ha="center", va="center", fontsize=11, color="#111111")

for x1, x2 in [(2.3, 3.0), (5.0, 5.7), (7.7, 8.4)]:
    ax.add_patch(FancyArrowPatch((x1, 2.02), (x2, 2.02), arrowstyle="-|>",
                                 mutation_scale=14, linewidth=1.2, color="#555555"))

ax.text(5.5, 3.55, "Public scRNA-seq cohort (Zenodo 10924853; Nat Commun 2024, PMID 39009587)",
        ha="center", fontsize=12, fontweight="bold")
ax.text(5.5, 3.05, "13 samples | 36,191 cells | 11 cell types | Harmony integration",
        ha="center", fontsize=10)
ax.text(5.5, 0.45, "Primary comparison: BP blister fluid vs BP skin vs HC skin.  BP blood NOT available in this subset.",
        ha="center", fontsize=9.5, color="#7a3b0b")

fig.savefig(root / "Fig0_study_design.png", dpi=300, bbox_inches="tight")
fig.savefig(root / "Fig0_study_design.pdf", bbox_inches="tight")
print("saved schematic")
