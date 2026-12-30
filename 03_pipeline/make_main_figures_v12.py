#!/usr/bin/env python3
"""Generate the four v12 main figures for the ambient-RNA decision-layer audit.

All numeric values are taken from the v11 manuscript and itsTables S54, S66-S73.
No value is inferred or rounded differently from the manuscript.
Output: PNG (300 dpi), PDF and LZW-compressed TIFF for journal submission.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT = Path(__file__).resolve().parents[1] / "submissions" / "JIDInnovations" / "05_Figures"
OUT.mkdir(parents=True, exist_ok=True)

BLUE = "#2F6FA8"
ORANGE = "#D97A22"
GREEN = "#2E9E7B"
RED = "#B4455A"
GREY = "#7A8794"
DARK = "#22262B"
GRID = "#DDE3E8"

# Journal figure convention: sans-serif throughout (Arial on Windows).
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "Helvetica", "DejaVu Sans"]


def style(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(DARK)
    ax.spines["bottom"].set_color(DARK)
    ax.tick_params(colors=DARK, labelsize=8)
    ax.yaxis.label.set_color(DARK)
    ax.xaxis.label.set_color(DARK)
    # matplotlib keeps separate Text objects for center/left titles; clear the
    # default centered one first so the title is not drawn twice.
    title = ax.get_title()
    ax.set_title("")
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
    print(f"wrote {name}.png/.pdf/.tiff")


def panel_label(ax, letter):
    # Place the panel letter clearly above the left-aligned title, never on top of it.
    ax.text(-0.085, 1.24, letter, transform=ax.transAxes, fontsize=12,
            fontweight="bold", color=DARK, va="bottom")


# ---------------------------------------------------------------------------
# Figure 1 — study design and contamination landscape
# ---------------------------------------------------------------------------
def fig1():
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 9.2))
    fig.subplots_adjust(hspace=0.42, wspace=0.30)

    # (a) study design
    ax = axes[0, 0]
    ax.axis("off")
    panel_label(ax, "a")
    boxes = [
        ("Public BP cohort (Zenodo 10924853)", "33 libraries | 95,463 cells | 4 compartments", "#E8DCEC"),
        ("QC2: scDblFinder + DecontX", "Harmony integration | per-sample pseudobulk", "#DCE8F2"),
        ("Benchmark families", "retention + power | spike-in truth | uncertainty | ablation", "#E1F0E6"),
        ("Cross-checks", "SoupX reduced | scCDC | decoupleR | UCell | PSO + AD transfer", "#F5E7D9"),
    ]
    for i, (head, sub, color) in enumerate(boxes):
        y = 0.86 - i * 0.235
        ax.add_patch(plt.Rectangle((0.04, y - 0.15), 0.92, 0.155, transform=ax.transAxes,
                                   facecolor=color, edgecolor=DARK, linewidth=0.8))
        ax.text(0.50, y - 0.055, head, transform=ax.transAxes, ha="center", va="center",
                fontsize=9.5, fontweight="bold", color=DARK)
        ax.text(0.50, y - 0.115, sub, transform=ax.transAxes, ha="center", va="center",
                fontsize=8.2, color=DARK)
        if i < 3:
            ax.annotate("", xy=(0.50, y - 0.178), xytext=(0.50, y - 0.158),
                        arrowprops=dict(arrowstyle="->", color=DARK, lw=1.2),
                        annotation_clip=False)
    ax.set_title("Study design and benchmark families")

    # (b) contamination by compartment
    ax = axes[0, 1]
    panel_label(ax, "b")
    labels = ["Keratinocyte\nBP skin", "Keratinocyte\nHC skin",
              "Fibroblast\nBP skin", "Fibroblast\nHC skin",
              "CD4 T\nPBMC", "NK\nPBMC", "B\nPBMC",
              "Keratin-labelled\nPBMC", "Basophil\nPBMC", "Neutrophil\nBP skin"]
    vals = [0.084, 0.106, 0.073, 0.051, 0.0105, 0.008, 0.011, 0.94, 0.915, 0.83]
    colors = [BLUE, BLUE, GREEN, GREEN, GREY, GREY, GREY, RED, RED, RED]
    y = np.arange(len(labels))
    ax.barh(y, vals, color=colors, zorder=3, height=0.68)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=7.5)
    ax.invert_yaxis()
    ax.set_xlabel("Mean DecontX contamination fraction")
    ax.set_xlim(0, 1.05)
    ax.set_title("Contamination is cell-type and compartment dependent")
    style(ax)
    ax.grid(axis="x", color=GRID, linewidth=0.7, zorder=0)
    ax.text(0.98, 0.93, "red = extreme / suspected mis-annotation",
            transform=ax.transAxes, ha="right", fontsize=7.2, color=RED)

    # (c) protocol sensitivity
    ax = axes[1, 0]
    panel_label(ax, "c")
    x = ["Discovery subset\n36,191 cells", "Full cohort\n95,463 cells"]
    v = [0.535, 0.051]
    bars = ax.bar(x, v, color=[ORANGE, BLUE], width=0.52, zorder=3)
    for b, t in zip(bars, ["0.535", "0.051"]):
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.012, t,
                ha="center", fontsize=9, fontweight="bold", color=DARK)
    ax.set_ylabel("HC-skin fibroblast contamination")
    ax.set_ylim(0, 0.62)
    ax.set_title("Same cells, ten-fold different estimate")
    style(ax)
    ax.text(0.5, 0.98, "identical labels and parameters; only cohort background differs",
            transform=ax.transAxes, ha="center", va="top", fontsize=7.4, color=DARK)

    # (d) doublet detectors
    ax = axes[1, 1]
    panel_label(ax, "d")
    x = ["scDblFinder", "DoubletFinder", "Overlap", "Union"]
    v = [2137, 2171, 358, 3950]
    bars = ax.bar(x, v, color=[BLUE, GREEN, RED, GREY], width=0.58, zorder=3)
    for b, t in zip(bars, ["2,137", "2,171", "358", "3,950"]):
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 70, t,
                ha="center", fontsize=8.5, fontweight="bold", color=DARK)
    ax.set_ylabel("Called doublets (36,191 cells)")
    ax.set_ylim(0, 4600)
    ax.set_title("Detectors agree on count, not on cells")
    style(ax)
    ax.text(0.03, 0.89, "Jaccard = 0.091  (9%)", transform=ax.transAxes,
            ha="left", fontsize=8.5, color=RED, fontweight="bold")

    save(fig, "Fig1_study_design_contamination")


# ---------------------------------------------------------------------------
# Figure 2 — retention, power and corrector dependence
# ---------------------------------------------------------------------------
def fig2():
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 9.2))
    fig.subplots_adjust(hspace=0.42, wspace=0.30)

    # (a) retention with exact Wilson 95% intervals over the raw-only
    # denominator counts (TablesS54: 22/60 and 1036/1194; TableS30: 724/797
    # and 2506/2693) so the power-coupling claim carries its uncertainty.
    ax = axes[0, 0]
    panel_label(ax, "a")
    labels = ["Keratinocytes", "Fibroblasts"]
    small = [86.8, 36.7]
    large = [93.1, 90.8]
    ci_small = [(84.7, 88.6), (25.6, 49.3)]
    ci_large = [(92.0, 94.0), (88.6, 92.7)]
    n_lab = ["1036/1194", "22/60"]
    x = np.arange(2)
    ax.bar(x - 0.18, small, 0.36, label="7 skin libraries", color=BLUE, zorder=3)
    ax.bar(x + 0.18, large, 0.36, label="13 skin libraries", color=RED, zorder=3)
    for i, (s, l) in enumerate(zip(small, large)):
        lo, hi = ci_small[i]
        ax.errorbar(i - 0.18, s, yerr=[[s - lo], [hi - s]], fmt="none",
                    ecolor=DARK, elinewidth=1.2, capsize=3.5, zorder=4)
        ax.text(i - 0.18, s + 1.8, f"{s}%", ha="center", fontsize=8.5,
                fontweight="bold", color=BLUE)
        lo2, hi2 = ci_large[i]
        ax.errorbar(i + 0.18, l, yerr=[[l - lo2], [hi2 - l]], fmt="none",
                    ecolor=DARK, elinewidth=1.2, capsize=3.5, zorder=4)
        # stagger the second label so close values (86.8/93.1) never collide
        ax.text(i + 0.18, l + 5.0, f"{l}%", ha="center", fontsize=8.5, fontweight="bold", color=RED)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("Significance retention (%)")
    ax.set_ylim(0, 112)
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    ax.set_title("Retention is power-coupled, not a cell-type property")
    style(ax)
    # Wilson CI semantics are stated in the figure legend; no in-panel note
    # survives without overlapping one of the four bars.
    ax.text(0.98, 0.52, "54.1 pp gap in fibroblasts\n(6.3 pp in keratinocytes)",
            transform=ax.transAxes, ha="right", fontsize=7.6, color=RED,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=GRID, lw=0.7))

    # (b) effect-size concordance
    ax = axes[0, 1]
    panel_label(ax, "b")
    rho_small = [0.983, 0.860]
    rho_large = [0.973, 0.977]
    ax.bar(x - 0.18, rho_small, 0.36, label="7 skin libraries", color=BLUE, zorder=3)
    ax.bar(x + 0.18, rho_large, 0.36, label="13 skin libraries", color=RED, zorder=3)
    for i, (s, l) in enumerate(zip(rho_small, rho_large)):
        ax.text(i - 0.18, s + 0.012, f"{s:.3f}", ha="center", fontsize=8.2, color=DARK)
        ax.text(i + 0.18, l + 0.012, f"{l:.3f}", ha="center", fontsize=8.2, color=DARK)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("Spearman rho (raw vs corrected log2FC)")
    ax.set_ylim(0, 1.12)
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    ax.set_title("Effect-size concordance changes far less than retention")
    style(ax)

    # (c) corrector-specific gene verdicts (TableS54)
    ax = axes[1, 0]
    panel_label(ax, "c")
    genes = ["CCL26", "TNC", "CCL13", "IFI27", "S100A8", "S100A9"]
    raw = [5.4108, 4.4085, 4.1377, 2.7339, 4.1744, 5.4371]
    dx = [4.777, 3.8656, 3.4115, 1.641, np.nan, np.nan]
    sx = [5.4149, 4.4109, 4.1416, 2.7824, 4.5477, 6.2372]
    xg = np.arange(len(genes))
    ax.bar(xg - 0.24, raw, 0.24, label="Raw", color=GREY, zorder=3)
    ax.bar(xg, dx, 0.24, label="DecontX", color=ORANGE, zorder=3)
    ax.bar(xg + 0.24, sx, 0.24, label="SoupX (reduced)", color=GREEN, zorder=3)
    for i in (4, 5):
        ax.text(i - 0.0, 0.20, "erased", ha="center", va="bottom", fontsize=7.6,
                color=ORANGE, fontweight="bold")
    ax.set_xticks(xg)
    ax.set_xticklabels(genes, rotation=30, ha="right", fontsize=8)
    ax.set_ylabel("log2FC (BP vs HC skin), fibroblasts")
    ax.set_ylim(0, 7.4)
    ax.legend(frameon=False, fontsize=8, ncol=3, loc="upper right")
    ax.set_title("Identical genes, opposite verdicts under two correctors")
    style(ax)

    # (d) matched-rho sensitivity (TableS66)
    ax = axes[1, 1]
    panel_label(ax, "d")
    rho = [0.01, 0.05, 0.07]
    retention = [100.0, 96.7, 96.7]
    lfc = [4.5432, 9.2908, 9.4721]
    ax.plot(rho, retention, "o-", color=BLUE, lw=2, label="Fibroblast retention (%)", zorder=3)
    for xv, yv in zip(rho, retention):
        ax.text(xv, yv + 1.3, f"{yv:.1f}%", ha="center", fontsize=7.8, color=BLUE)
    ax.set_xlabel("SoupX fixed global rho")
    ax.set_ylabel("Retention (%)", color=BLUE)
    ax.set_ylim(80, 108)
    ax.set_title("Matching rho does not reproduce DecontX (36.7%)")
    style(ax)
    ax2 = ax.twinx()
    ax2.plot(rho, lfc, "s--", color=RED, lw=1.8, label="S100A8 log2FC", zorder=4)
    for xv, yv in zip(rho, lfc):
        ax2.text(xv, yv + 0.35, f"{yv:.2f}", ha="center", fontsize=7.8, color=RED)
    ax2.set_ylabel("S100A8 log2FC", color=RED)
    ax2.set_ylim(0, 12)
    ax2.tick_params(colors=RED, labelsize=8)
    ax2.spines["top"].set_visible(False)
    ax2.spines["left"].set_visible(False)
    ax2.spines["right"].set_color(RED)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, frameon=False, fontsize=7.8, loc="center right")

    save(fig, "Fig2_power_corrector")


# ---------------------------------------------------------------------------
# Figure 3 — CCS, uncertainty and the decision gate
# ---------------------------------------------------------------------------
def fig3():
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 9.2))
    fig.subplots_adjust(hspace=0.42, wspace=0.32)

    # (a) CCS bootstrap intervals (TableS70)
    ax = axes[0, 0]
    panel_label(ax, "a")
    names = ["AD keratinocyte", "PSO keratinocyte", "BP keratinocyte",
             "PSO fibroblast", "BP fibroblast"]
    mu = np.array([0.9268, 0.9489, 0.9525, 0.9565, 0.6964])
    lo = np.array([0.9024, 0.9424, 0.9427, 0.9464, 0.6339])
    hi = np.array([0.9495, 0.9550, 0.9618, 0.9657, 0.7589])
    y = np.arange(len(names))
    ax.errorbar(mu, y, xerr=[mu - lo, hi - mu], fmt="o", color=DARK,
                ecolor=BLUE, elinewidth=1.6, capsize=4, markersize=6, zorder=3)
    ax.set_yticks(y)
    ax.set_yticklabels(names, fontsize=8)
    ax.set_xlabel("Corrector Concordance Score (bootstrap 95% CI)")
    ax.set_xlim(0.58, 1.0)
    ax.set_title("CCS precision depends on cohort power")
    style(ax)
    ax.grid(axis="x", color=GRID, linewidth=0.7, zorder=0)
    ax.axvline(0.9, color=GREY, linestyle=":", lw=1)
    ax.text(0.9, len(names) - 0.28, " dual-corrector gate = 0.90",
            fontsize=7.4, color=GREY, ha="left", va="top")

    # (b) tool-specific fraction
    ax = axes[0, 1]
    panel_label(ax, "b")
    groups = ["BP\nfibroblast", "AD\nfibroblast", "PSO\nfibroblast", "BP\nkeratinocyte", "AD\nkeratinocyte"]
    specific = [63.3, 28.6, 6.2, 11.6, 18.8]
    bases = ["60", "14", "1,245", "1,194", "309"]
    # colour encodes compartment: orange = dermal fibroblast contrasts,
    # blue = epidermal keratinocyte contrasts (n = raw-significant base).
    bars = ax.bar(groups, specific,
                  color=[ORANGE, ORANGE, ORANGE, BLUE, BLUE], width=0.58, zorder=3)
    for b, s, n in zip(bars, specific, bases):
        ax.text(b.get_x() + b.get_width() / 2, s + 2.0, f"{s}%\n(n={n})", ha="center",
                va="bottom", fontsize=7.8, fontweight="bold", color=DARK)
    ax.set_ylabel("Tool-specific genes (%)")
    ax.set_ylim(0, 78)
    ax.text(0.98, 0.96, "colour = compartment (dermal / epidermal)",
            transform=ax.transAxes, ha="right", va="top", fontsize=7.2, color=GREY)
    ax.set_title("Tool-specific fraction is inversely coupled to raw-significant base")
    style(ax)

    # (c) dual-corrector gate (TableS71)
    ax = axes[1, 0]
    panel_label(ax, "c")
    labels = ["BP\nfibroblast", "BP\nkeratinocyte", "PSO\nfibroblast", "PSO\nkeratinocyte", "AD\nkeratinocyte"]
    sens = [39.3, 91.3, 93.0, 91.1, 87.5]
    erase = [0.0, 0.71, 1.67, 1.12, 2.09]
    x = np.arange(len(labels))
    bars = ax.bar(x, sens, color=BLUE, width=0.56, zorder=3)
    for b, v in zip(bars, sens):
        ax.text(b.get_x() + b.get_width() / 2, v + 1.8, f"{v:.1f}%", ha="center",
                fontsize=8.2, fontweight="bold", color=DARK)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.8)
    ax.set_ylabel("Sensitivity of dual-corrector gate (%)")
    ax.set_ylim(0, 108)
    ax.set_title("Strict gate is conservative in low-power dermal contrasts")
    style(ax)
    ax2 = ax.twinx()
    ax2.plot(x, erase, "o--", color=RED, lw=1.6, markersize=5, label="False erasure")
    ax2.set_ylabel("False erasure (%)", color=RED)
    ax2.set_ylim(0, 5)
    ax2.tick_params(colors=RED, labelsize=8)
    ax2.spines["top"].set_visible(False)
    ax2.spines["left"].set_visible(False)
    ax2.spines["right"].set_color(RED)
    ax2.text(0.98, 0.94, "False erasure (%)", transform=ax2.transAxes,
             ha="right", fontsize=7.8, color=RED)

    # (d) three-state verdict
    ax = axes[1, 1]
    panel_label(ax, "d")
    cohorts = ["BP pilot\n(60 genes)", "Psoriasis\n(1,245 genes)", "Atopic dermatitis\n(14 genes)"]
    ccs = [0.5, 0.0, 0.0]
    note = ["retained by SoupX only", "erased by both", "erased by both"]
    colors = [ORANGE, RED, RED]
    bars = ax.bar(cohorts, ccs, color=colors, width=0.52, zorder=3)
    for b, v, t in zip(bars, ccs, note):
        ax.text(b.get_x() + b.get_width() / 2, v + 0.022, f"CCS = {v:.1f}",
                ha="center", fontsize=8.6, fontweight="bold", color=DARK)
        if v > 0:
            # two-line white note fits inside the widest bar without clipping
            ax.text(b.get_x() + b.get_width() / 2, v * 0.5, t.replace(" by ", "\nby "),
                    ha="center", va="center", fontsize=6.8, color="white")
        else:
            ax.text(b.get_x() + b.get_width() / 2, 0.045, t, ha="center",
                    fontsize=7.2, color=RED)
    ax.set_ylabel("CCS of fibroblast S100A8/A9")
    ax.set_ylim(0, 0.68)
    ax.set_title("The myeloid-alarmin verdict has three states")
    style(ax)
    ax.text(0.98, 0.88, "single-corrector reporting hides this",
            transform=ax.transAxes, ha="right", fontsize=7.8, color=DARK)

    save(fig, "Fig3_CCS_decision_gate")


# ---------------------------------------------------------------------------
# Figure 4 — spike-in truth, count integrity and third corrector
# ---------------------------------------------------------------------------
def fig4():
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 9.2))
    fig.subplots_adjust(hspace=0.42, wspace=0.30)

    # (a) spike-in removal
    ax = axes[0, 0]
    panel_label(ax, "a")
    level = [5, 10, 20]
    removal = [97.1, 89.5, 50.1]
    ax.plot(level, removal, "o-", color=RED, lw=2.2, markersize=7, zorder=3)
    for xv, yv in zip(level, removal):
        ax.text(xv, yv + 2.6, f"{yv}%", ha="center", fontsize=8.5,
                fontweight="bold", color=RED)
    ax.set_xlabel("Spike-in level (% of target UMI)")
    ax.set_ylabel("Spiked keratin reads removed from fibroblasts (%)")
    ax.set_ylim(35, 108)
    ax.set_xticks(level)
    ax.set_title("Removal degrades at 20% contamination")
    style(ax)

    # (b) calibration
    ax = axes[0, 1]
    panel_label(ax, "b")
    expected = [0.107, 0.157, 0.257]
    estimated = [0.115, 0.156, 0.139]
    x = np.arange(3)
    ax.plot(x, expected, "s--", color=GREY, lw=1.8, label="Expected", zorder=3)
    ax.plot(x, estimated, "o-", color=BLUE, lw=2.2, label="DecontX estimate", zorder=4)
    for i, (e, t) in enumerate(zip(expected, estimated)):
        ax.text(i, e + 0.012, f"{e:.3f}", ha="center", fontsize=7.8, color=GREY)
        ax.text(i, t - 0.022, f"{t:.3f}", ha="center", fontsize=7.8, color=BLUE)
    ax.set_xticks(x)
    ax.set_xticklabels(["5%", "10%", "20%"])
    ax.set_xlabel("Spike-in level")
    ax.set_ylabel("Contamination fraction")
    ax.set_ylim(0.0, 0.30)
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    ax.set_title("Calibration fails at the highest spike-in")
    style(ax)
    ax.annotate("under-estimated", xy=(2, 0.139), xytext=(1.35, 0.065),
                arrowprops=dict(arrowstyle="->", color=RED, lw=1.1),
                fontsize=8, color=RED)

    # (c) count integrity (TableS67)
    ax = axes[1, 0]
    panel_label(ax, "c")
    metrics = ["Counts removed\n(% of raw)", "Housekeeping\nretained (%)",
               "Keratin panel in\nfibroblasts retained (%)"]
    dx = [5.21, 93.98, 1.53]
    sx = [1.00, 98.98, 97.61]
    xm = np.arange(3)
    ax.bar(xm - 0.18, dx, 0.36, color=ORANGE, label="DecontX", zorder=3)
    ax.bar(xm + 0.18, sx, 0.36, color=GREEN, label="SoupX (reduced)", zorder=3)
    for i, (d, s) in enumerate(zip(dx, sx)):
        ax.text(i - 0.18, d + 1.7, f"{d:.2f}", ha="center", fontsize=7.6, color=DARK)
        ax.text(i + 0.18, s + 1.7, f"{s:.2f}", ha="center", fontsize=7.6, color=DARK)
    ax.set_xticks(xm)
    ax.set_xticklabels(metrics, fontsize=7.8)
    ax.set_ylabel("Percentage")
    ax.set_ylim(0, 118)
    ax.legend(frameon=False, fontsize=8, loc="upper center", ncol=2)
    ax.set_title("Neither corrector invented counts; removal differs sharply")
    style(ax)
    ax.text(0.98, 0.60, "counts added = 0 for both",
            transform=ax.transAxes, ha="right", fontsize=8, color=DARK)

    # (d) third corrector (TableS72)
    ax = axes[1, 1]
    panel_label(ax, "d")
    genes = ["CCL26", "TNC", "IFI27", "S100A8", "S100A9"]
    raw = [5.4108, 4.4085, 2.7339, 4.1744, 5.4371]
    dx = [4.777, 3.8656, 1.641, np.nan, np.nan]
    sx = [5.4149, 4.4109, 2.7824, 4.5477, 6.2372]
    sc = [5.4105, 4.4067, 2.2535, 4.0897, 5.3236]
    xg = np.arange(len(genes))
    w = 0.20
    ax.bar(xg - 1.5 * w, raw, w, color=GREY, label="Raw", zorder=3)
    ax.bar(xg - 0.5 * w, dx, w, color=ORANGE, label="DecontX", zorder=3)
    ax.bar(xg + 0.5 * w, sx, w, color=GREEN, label="SoupX", zorder=3)
    ax.bar(xg + 1.5 * w, sc, w, color=BLUE, label="scCDC", zorder=3)
    for i in (3, 4):
        ax.text(i - 0.5 * w, 0.18, "erased", ha="center", fontsize=7.2,
                color=ORANGE, fontweight="bold")
    ax.set_xticks(xg)
    ax.set_xticklabels(genes, fontsize=8)
    ax.set_ylabel("log2FC (BP vs HC skin), fibroblasts")
    ax.set_ylim(0, 7.4)
    ax.legend(frameon=False, fontsize=7.6, ncol=4, loc="upper right")
    ax.set_title("scCDC sides with SoupX; CCL26/TNC invariant")
    style(ax)
    ax.text(0.98, 0.55, "fibroblast retention 83.3% (scCDC)\nkeratinocyte 99.4%",
            transform=ax.transAxes, ha="right", fontsize=7.6, color=DARK,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=GRID, lw=0.7))

    save(fig, "Fig4_truth_integrity_third_corrector")


if __name__ == "__main__":
    fig1()
    fig2()
    fig3()
    fig4()
    print("All v12 main figures generated in", OUT)
