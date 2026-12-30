#!/usr/bin/env python3
"""Figure 5 (v14): Q1-aligned truth-error, structure and specificity metrics.

Tool colours follow the journal-wide convention fixed in make_main_figures_v12.py
(Raw=grey, DecontX=orange, SoupX=green, scCDC=blue) so the same tool keeps the
same colour in every figure.

All values are read from the v14 generated tables; nothing is hard-coded:
  TableS74_q1_structural_metrics.csv
  TableS75_q1_marker_specificity.csv
  TableS76_q1_truth_error.csv
  TableS77_q1_truth_panels.csv
Outputs PNG (300 dpi), PDF and LZW TIFF into the submission Figures folder.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TAB = ROOT / "05_report/tables"
OUT = ROOT / "submissions/JIDInnovations/05_Figures"
OUT.mkdir(parents=True, exist_ok=True)

BLUE = "#2F6FA8"; ORANGE = "#D97A22"; GREEN = "#2E9E7B"
RED = "#B4455A"; GREY = "#7A8794"; DARK = "#22262B"; GRID = "#DDE3E8"

# Journal figure convention: sans-serif throughout (Arial on Windows).
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "Helvetica", "DejaVu Sans"]
# Tool colour convention must match make_main_figures_v12.py (Fig4d):
# Raw=grey, DecontX=orange, SoupX=green, scCDC=blue.
TOOLC = {"DecontX": ORANGE, "SoupX": GREEN, "scCDC": BLUE, "raw": GREY}


def style(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(DARK)
    ax.spines["bottom"].set_color(DARK)
    ax.tick_params(colors=DARK, labelsize=8)
    ax.yaxis.label.set_color(DARK); ax.xaxis.label.set_color(DARK)
    title = ax.get_title(); ax.set_title("")
    ax.set_title(title, color=DARK, fontsize=9.5, fontweight="bold", loc="left")
    ax.grid(axis="y", color=GRID, linewidth=0.7, zorder=0)
    ax.set_axisbelow(True)


def save(fig, name):
    for ext in ("png", "pdf", "tiff"):
        kwargs = dict(bbox_inches="tight", facecolor="white")
        if ext == "png":
            kwargs.update(dpi=300)
        elif ext == "tiff":
            kwargs.update(dpi=300, pil_kwargs={"compression": "tiff_lzw"})
        fig.savefig(OUT / f"{name}.{ext}", **kwargs)
    plt.close(fig)
    print("wrote", name)


def panel_label(ax, letter):
    ax.text(-0.085, 1.24, letter, transform=ax.transAxes, fontsize=12,
            fontweight="bold", color=DARK, va="bottom")


def main():
    s74 = pd.read_csv(TAB / "TableS74_q1_structural_metrics.csv")
    s75 = pd.read_csv(TAB / "TableS75_q1_marker_specificity.csv")
    s76 = pd.read_csv(TAB / "TableS76_q1_truth_error.csv")
    s77 = pd.read_csv(TAB / "TableS77_q1_truth_panels.csv")

    fig, axes = plt.subplots(2, 2, figsize=(12.5, 9.2))
    fig.subplots_adjust(hspace=0.48, wspace=0.30)

    # (a) per-cell truth error across contamination levels and tools
    ax = axes[0, 0]
    for tool, grp in s76.groupby("tool"):
        grp = grp.sort_values("fraction")
        ax.plot(100 * grp["fraction"], grp["RMSLE"], marker="o", lw=1.8,
                color=TOOLC.get(tool, GREY), label=tool)
    ax.set_xlabel("spiked ambient fraction (%)")
    ax.set_ylabel("RMSLE of estimated-vs-truth fraction")
    ax.set_title("Per-cell contamination error against spike-in truth")
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    style(ax); panel_label(ax, "a")

    # (b) downstream structure: row-normalised heatmap with annotated values
    ax = axes[0, 1]
    keys = ["average_silhouette_width", "neighbour_purity", "knn30_overlap_with_raw"]
    labels = ["Silhouette", "Neighbour purity", "k-NN(30) overlap"]
    arms = ["raw", "DecontX", "SoupX"]
    mat = np.array([[float(s74[(s74.arm == a) & (s74.metric == k)]["value"].iloc[0])
                     for a in arms] for k in keys])
    norm = mat / mat.max(axis=1, keepdims=True)
    ax.imshow(norm, cmap="Blues", aspect="auto", vmin=0.55, vmax=1.05)
    ax.set_xticks(range(3), arms)
    ax.set_yticks(range(3), labels)
    for i in range(3):
        for j in range(3):
            ax.text(j, i, f"{mat[i, j]:.3f}", ha="center", va="center",
                    color="white" if norm[i, j] < 0.80 else DARK,
                    fontsize=9, fontweight="bold")
    ax.set_title("Structure: broad gain, local k-NN cost")
    ax.grid(False)
    style(ax); panel_label(ax, "b")

    # (c) cross-lineage marker specificity
    ax = axes[1, 0]
    panels = ["keratin", "immune", "fibroblast", "endothelial"]
    x = np.arange(len(panels)); w = 0.26
    for k, arm in enumerate(arms):
        vals = [float(s75[(s75.panel == p) & (s75.arm == arm)]["off_target_positive_fraction"].iloc[0])
                for p in panels]
        bars = ax.bar(x + (k - 1) * w, np.array(vals) * 100, w,
                      color=TOOLC.get(arm, GREY), label=arm, zorder=3)
        for b, v in zip(bars, vals):
            ax.text(b.get_x() + b.get_width() / 2, v * 100 + 1.2, f"{v*100:.1f}",
                    ha="center", fontsize=7.2, color=DARK)
    ax.set_xticks(x, ["keratin", "immune", "fibro", "endo"])
    ax.set_ylabel("off-target cells with marker (%)")
    ax.set_title("Cross-lineage marker leakage")
    ax.legend(frameon=False, fontsize=8, ncol=3, loc="upper right")
    style(ax); panel_label(ax, "c")

    # (d) panel recovery at the highest spike-in level
    ax = axes[1, 1]
    sub = s77[np.isclose(s77["fraction"], 0.20)]
    metrics = ["keratin_removal_fraction", "immune_removal_fraction", "housekeeping_retention"]
    labels_d = ["keratin removed", "immune removed", "housekeeping kept"]
    x = np.arange(3); w = 0.26
    for k, tool in enumerate(["DecontX", "SoupX", "scCDC"]):
        vals = []
        for m in metrics:
            row = sub[sub.tool == tool]
            vals.append(float(row[m].iloc[0]) if len(row) else np.nan)
        bars = ax.bar(x + (k - 1) * w, np.array(vals) * 100, w,
                      color=TOOLC.get(tool, GREY), label=tool, zorder=3)
        for b, v in zip(bars, vals):
            if np.isfinite(v):
                ax.text(b.get_x() + b.get_width() / 2, v * 100 + 1.2, f"{v*100:.0f}",
                        ha="center", fontsize=7.2, color=DARK)
    ax.set_xticks(x, labels_d)
    ax.set_ylim(0, 112)
    ax.set_ylabel("percent of panel counts (%)")
    ax.set_title("Truth-panel recovery at 20% spike-in")
    ax.legend(frameon=False, fontsize=8, ncol=3, loc="upper left")
    style(ax); panel_label(ax, "d")

    fig.suptitle("Q1-aligned benchmark metrics: truth error, structure and specificity",
                 fontsize=12, fontweight="bold", color=DARK, y=0.995)
    save(fig, "Fig5_q1_benchmark_metrics")


if __name__ == "__main__":
    main()
