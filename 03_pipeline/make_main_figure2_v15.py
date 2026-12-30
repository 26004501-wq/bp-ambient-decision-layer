#!/usr/bin/env python3
"""v15 Figure 2 — adds panel (e): exhaustive power-downsampling dose-response.

Panels a-d are unchanged from make_main_figures_v12.py (same values, same
conventions). Panel (e) reads TableS79_power_downsampling.csv directly: every
feasible smaller draw of the full-cohort skin pseudobulk (4+3, 5+3, 4+8, 5+8)
is recomputed with the identical DE stability pipeline. The (5+8) point must
reproduce the published full-cohort retention (90.8% fib / 93.1% ker).
"""
from pathlib import Path
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT = Path(__file__).resolve().parents[1] / "submissions" / "JIDInnovations" / "05_Figures"
TAB = Path(__file__).resolve().parents[1] / "05_report" / "tables"
OUT.mkdir(parents=True, exist_ok=True)

BLUE = "#2F6FA8"
ORANGE = "#D97A22"
GREEN = "#2E9E7B"
RED = "#B4455A"
GREY = "#7A8794"
DARK = "#22262B"
GRID = "#DDE3E8"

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
    ax.text(-0.085, 1.24, letter, transform=ax.transAxes, fontsize=12,
            fontweight="bold", color=DARK, va="bottom")


def fig2():
    fig, axes = plt.subplots(2, 3, figsize=(17.0, 9.2))
    fig.subplots_adjust(hspace=0.46, wspace=0.34)

    # (a) retention with exact Wilson 95% intervals (unchanged from v12)
    ax = axes[0, 0]
    panel_label(ax, "a")
    labels = ["Keratinocytes", "Fibroblasts"]
    small = [86.8, 36.7]
    large = [86.7, 89.8]
    ci_small = [(84.7, 88.6), (25.6, 49.3)]
    ci_large = [(85.5, 87.9), (87.5, 91.7)]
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
        ax.text(i + 0.18, l + 5.0, f"{l}%", ha="center", fontsize=8.5, fontweight="bold", color=RED)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("Significance retention (%)")
    ax.set_ylim(0, 124)
    ax.legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(0.0, 1.02))
    ax.set_title("Retention is power-coupled, not a cell-type property", pad=16)
    style(ax)
    ax.text(0.98, 0.52, "53.1 pp gap in fibroblasts\n(keratinocytes flat, -0.1 pp)",
            transform=ax.transAxes, ha="right", fontsize=7.6, color=RED,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=GRID, lw=0.7))

    # (b) effect-size concordance (unchanged)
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

    # (c) corrector-specific gene verdicts (unchanged)
    ax = axes[0, 2]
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
        ax.text(i, 0.20, "erased", ha="center", va="bottom", fontsize=7.6,
                color=ORANGE, fontweight="bold")
    ax.set_xticks(xg)
    ax.set_xticklabels(genes, rotation=30, ha="right", fontsize=8)
    ax.set_ylabel("log2FC (BP vs HC skin), fibroblasts")
    ax.set_ylim(0, 7.4)
    ax.legend(frameon=False, fontsize=8, ncol=3, loc="upper right")
    ax.set_title("Identical genes, opposite verdicts under two correctors")
    style(ax)

    # (d) matched-rho sensitivity (unchanged)
    ax = axes[1, 0]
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

    # (e) NEW: exhaustive power-downsampling dose-response (TableS79)
    ax = axes[1, 1]
    panel_label(ax, "e")
    rows = []
    with open(TAB / "TableS79_power_downsampling.csv") as fh:
        for r in csv.DictReader(fh):
            rows.append((r["ct"], int(r["n_bp"]), int(r["n_hc"]), float(r["retention"])))
    designs = [(4, 3), (5, 3), (4, 8), (5, 8)]
    xpos = [sum(d) for d in designs]
    xs = np.arange(len(designs))
    specs = [("Fibroblast", RED, "Fibroblasts"), ("Keratinocyte", BLUE, "Keratinocytes")]
    off = -0.16
    for ct, col, lab in specs:
        meds = []
        for k, (nb, nh) in enumerate(designs):
            v = np.array([r for c, b, h, r in rows if c == ct and b == nb and h == nh]) * 100
            jitter = (np.random.RandomState(7 + k).uniform(-0.05, 0.05, len(v))
                      if len(v) > 1 else np.array([0.0]))
            ax.scatter(xs[k] + off + jitter, v, s=7, alpha=0.30, color=col, zorder=3, linewidths=0)
            meds.append(np.median(v) if len(v) else np.nan)
        ax.plot(xs + off, meds, "o-", color=col, lw=1.8, ms=5, zorder=4)
        # stagger the two right-edge labels so 90.8 and 93.1 never collide
        dy = -6.5 if ct == "Fibroblast" else 4.5
        va = "top" if ct == "Fibroblast" else "bottom"
        ax.text(xs[-1] + off + 0.14, meds[-1] + dy, f"{meds[-1]:.1f}%", fontsize=7.8,
                fontweight="bold", color=col, va=va)
        off += 0.32
    ax.set_xticks(xs)
    ax.set_xticklabels([f"{b}BP+{h}HC\n({b + h} libs)" for (b, h) in designs])
    ax.set_ylabel("Significance retention (%)")
    ax.set_ylim(0, 104)
    ax.set_title("Every smaller draw, same pipeline: retention tracks power")
    style(ax)

    # (f) slot kept empty for balanced layout
    axes[1, 2].axis("off")

    save(fig, "Fig2_power_corrector")


if __name__ == "__main__":
    fig2()
    print("v15 Figure 2 regenerated in", OUT)
