#!/usr/bin/env python3
"""Figure 6 (v14): programme-level stability and cross-disease decision structure.

Values are read from Tables S55/S56/S60/S70; no number is hard-coded.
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
BLUE = "#2F6FA8"; ORANGE = "#D97A22"; GREEN = "#2E9E7B"
RED = "#B4455A"; GREY = "#7A8794"; DARK = "#22262B"; GRID = "#DDE3E8"

# Journal figure convention: sans-serif throughout (Arial on Windows).
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "Helvetica", "DejaVu Sans"]


def style(ax):
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(DARK); ax.spines["bottom"].set_color(DARK)
    ax.tick_params(colors=DARK, labelsize=7.5)
    ax.yaxis.label.set_color(DARK); ax.xaxis.label.set_color(DARK)
    title = ax.get_title(); ax.set_title("")
    ax.set_title(title, color=DARK, fontsize=9.5, fontweight="bold", loc="left")
    ax.grid(axis="y", color=GRID, linewidth=0.7, zorder=0); ax.set_axisbelow(True)


def save(fig, name):
    for ext in ("png", "pdf", "tiff"):
        kwargs = dict(bbox_inches="tight", facecolor="white")
        if ext == "png": kwargs.update(dpi=300)
        elif ext == "tiff": kwargs.update(dpi=300, pil_kwargs={"compression": "tiff_lzw"})
        fig.savefig(OUT / f"{name}.{ext}", **kwargs)
    plt.close(fig); print("wrote", name)


def panel_label(ax, letter):
    ax.text(-0.085, 1.24, letter, transform=ax.transAxes, fontsize=12,
            fontweight="bold", color=DARK, va="bottom")


def main():
    hall = pd.read_csv(TAB / "TableS55_activity_stability_hallmark.csv")
    c3 = pd.read_csv(TAB / "TableS56_activity_stability_c3_tft.csv")
    s60 = pd.read_csv(TAB / "TableS60_ccs_summary.csv")
    s70 = pd.read_csv(TAB / "TableS70_ccs_bootstrap_ci.csv")
    act = pd.concat([hall, c3], ignore_index=True)
    act["label"] = act["assay"].map({"hallmark": "Hallmark", "c3_tft": "C3 TFT"}) + " " + act["celltype"]
    order = ["Hallmark Keratinocyte", "Hallmark Fibroblast", "C3 TFT Keratinocyte", "C3 TFT Fibroblast"]
    act = act.set_index("label").loc[order].reset_index()

    fig, axes = plt.subplots(2, 2, figsize=(12.5, 9.2))
    fig.subplots_adjust(hspace=0.48, wspace=0.30)

    ax = axes[0, 0]
    # colour = gene-set family (Hallmark vs C3), not a decorative rainbow
    bars = ax.bar(range(4), act["spearman_rho"],
                  color=[BLUE, BLUE, GREEN, GREEN], zorder=3)
    ax.set_ylim(0.94, 1.005)
    for b, v in zip(bars, act["spearman_rho"]):
        ax.text(b.get_x() + b.get_width()/2, v + 0.001, f"{v:.3f}", ha="center", fontsize=8,
                fontweight="bold", color=DARK)
    ax.set_xticks(range(4), ["Hallmark\nkerat.", "Hallmark\nfibro.", "C3 TFT\nkerat.", "C3 TFT\nfibro."])
    ax.set_ylabel("Spearman rho, raw vs corrected")
    ax.set_title("Programme-level effect sizes survive correction")
    style(ax); panel_label(ax, "a")

    ax = axes[0, 1]
    x = np.arange(4); w = 0.34
    ax.bar(x - w/2, act["top_quartile_retention"], w, color=BLUE, label="top-quartile retention", zorder=3)
    ax.bar(x + w/2, act["top10_jaccard"], w, color=ORANGE, label="top-10 Jaccard", zorder=3)
    ax.set_xticks(x, ["Hallmark\nkerat.", "Hallmark\nfibro.", "C3 TFT\nkerat.", "C3 TFT\nfibro."])
    ax.set_ylim(0, 1.25)
    ax.set_ylabel("stability fraction")
    ax.set_title("Top activity sets are largely retained")
    ax.legend(frameon=False, fontsize=7.5, ncol=2, loc="upper center")
    style(ax); panel_label(ax, "b")

    ax = axes[1, 0]
    # (c) quantitative power-CCS coupling: CCS against the raw-significant
    # base on a log scale (TableS70). This complements Fig. 3a — which ranks
    # cohorts for precision against the pre-specified gate — by showing the
    # scaling relationship itself; colour = compartment as in Fig. 6d.
    s70 = s70.sort_values("n_raw_significant")
    xk = s70["n_raw_significant"].values.astype(float)
    colk = ["#E69F00" if "ibro" in c else "#0072B2" for c in s70["celltype"]]
    ax.errorbar(xk, s70["mean_CCS"],
                yerr=[s70["mean_CCS"] - s70["CCS_CI_low"], s70["CCS_CI_high"] - s70["mean_CCS"]],
                fmt="none", ecolor=GREY, elinewidth=1.2, capsize=3, zorder=2)
    ax.scatter(xk, s70["mean_CCS"], s=42, c=colk, zorder=3)
    for j, (xv, yv, name) in enumerate(zip(xk, s70["mean_CCS"], s70["cohort"])):
        # alternate the label offset so near-overlapping neighbours (BP ker1
        # and PSO fibroblast have almost identical bases) stay legible
        dy = 6 if j % 2 == 0 else -12
        ax.annotate(name.split("_")[0], (xv, yv), textcoords="offset points",
                    xytext=(4, dy), fontsize=6.8, color=GREY)
    ax.set_xscale("log")
    ax.set_xlim(40, 4200)
    ax.set_ylim(0.55, 1.02)
    ax.set_xlabel("raw-significant genes (log scale)")
    ax.set_ylabel("mean CCS")
    ax.set_title("Concordance scales with cohort power")
    ax.axhline(0.90, color=GREY, linestyle=":", lw=0.9, zorder=1)
    ax.text(42, 0.903, "gate = 0.90", fontsize=6.8, color=GREY, va="bottom")
    style(ax); panel_label(ax, "c")

    ax = axes[1, 1]
    piv = s60.pivot_table(index=["cohort", "celltype"], columns="verdict",
                          values="n_genes", aggfunc="sum", fill_value=0)
    for col in ["robust", "tool-specific", "erased"]:
        if col not in piv: piv[col] = 0
    frac = piv.div(piv.sum(axis=1), axis=0)
    labels = [f"{c.split('_')[0]} {ct}" for c, ct in frac.index]
    bottom = np.zeros(len(frac))
    # Okabe-Ito colours: blue/orange/grey are safe for deuteranopia
    # (red-green pairs are not).
    for col, color in [("robust", "#0072B2"), ("tool-specific", "#E69F00"),
                       ("erased", "#8C8C8C")]:
        vals = frac[col].values
        ax.barh(np.arange(len(frac)), vals, left=bottom, color=color, label=col, zorder=3)
        bottom += vals
    ax.set_yticks(np.arange(len(frac)), labels)
    ax.set_xlabel("fraction of raw-significant genes")
    ax.set_title("Verdict structure replicates across diseases")
    # stacked bars span the full x-range, so the legend needs an opaque
    # backdrop to stay legible over the AD-fibroblast bar tail.
    ax.legend(frameon=True, framealpha=0.9, facecolor="white",
              edgecolor=GRID, fontsize=7.5, ncol=3, loc="lower right")
    style(ax); panel_label(ax, "d")

    fig.suptitle("Programme-level stability and cross-disease decision structure",
                 fontsize=12, fontweight="bold", color=DARK, y=0.995)
    save(fig, "Fig6_programme_crossdisease")


if __name__ == "__main__":
    main()
