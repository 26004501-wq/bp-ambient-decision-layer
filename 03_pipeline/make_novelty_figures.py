#!/usr/bin/env python3
"""FigF13: cross-cohort soup-mismatch gradient (from TableS111b)."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project")
TAB = ROOT / "05_report/tables"
OUT = ROOT / "05_report/field_figures/FigF13_crosscohort_soup_mismatch.png"

SRC_LABEL = {
    "matched_BP_keratinocyte": "matched\n(BP skin keratin)",
    "mismatched_AD_keratinocyte": "cross-disease\n(AD skin keratin)",
    "mismatched_BP_PBMC_immune": "cross-compartment\n(BP PBMC immune)",
}
ORDER = list(SRC_LABEL)
TOOLS = ["DecontX", "SoupX"]
COLORS = {"DecontX": "#e8871a", "SoupX": "#2b6cb0"}
FRACS = ["0.05", "0.2"]
FRAC_COLORS = {"0.05": "#4caf50", "0.2": "#c62828"}

with open(TAB / "TableS111b_crosscohort_mismatch_summary.csv", encoding="utf-8-sig") as fh:
    rows = [r for r in csv.DictReader(fh)]

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9.5})
panels = [
    ("spiked_removal", "Spiked-source panel removal", (0, 1.05), "{:.2f}"),
    ("CCC", "Per-cell calibration CCC vs added fraction", (-0.05, 0.75), "{:.3f}"),
    ("keratin_retention", "Unspiked keratin-panel retention", (0, 1.05), "{:.2f}"),
    ("housekeeping_retention", "Unspiked housekeeping retention", (0, 1.05), "{:.2f}"),
]
fig, axes = plt.subplots(2, 2, figsize=(9.4, 7.0))
for ax, (col, title, ylim, fmt) in zip(axes.flat, panels):
    width = 0.18
    for ti, tool in enumerate(TOOLS):
        for fi, fr in enumerate(FRACS):
            xs, ys = [], []
            for si, src in enumerate(ORDER):
                m = [r for r in rows
                     if r["source"] == src and r["tool"] == tool and r["fraction"] == fr]
                if not m:
                    continue
                v = float(m[0][col])
                x = si + (ti - 0.5) * 0.36 + (fi - 0.5) * 0.17
                xs.append(x)
                ys.append(v)
                ax.text(x, min(v, ylim[1]) + 0.02, fmt.format(v),
                        ha="center", va="bottom", fontsize=7.2,
                        color=COLORS[tool])
            ax.bar(xs, ys, width=width, color=FRAC_COLORS[fr],
                   edgecolor=COLORS[tool], linewidth=1.2,
                   label=f"{tool} {int(float(fr)*100)}%" if si == 0 and False else None)
    ax.set_xticks(range(len(ORDER)))
    ax.set_xticklabels([SRC_LABEL[s] for s in ORDER], fontsize=8.5)
    ax.set_ylim(*ylim)
    ax.set_title(title, fontsize=10.5)
    ax.spines[["top", "right"]].set_visible(False)
    ax.axhline(1.0 if "retention" in col or "removal" in col else 0.0,
               color="#999", linewidth=0.6, linestyle=":")

handles = [plt.Rectangle((0, 0), 1, 1, facecolor=FRAC_COLORS[f],
                         edgecolor=COLORS[t], linewidth=1.2)
           for t in TOOLS for f in FRACS]
labels = [f"{t} {int(float(f)*100)}%" for t in TOOLS for f in FRACS]
fig.legend(handles, labels, ncol=4, loc="upper center",
           bbox_to_anchor=(0.5, 1.02), frameon=False, fontsize=9)
fig.suptitle("Corrector response vs ambient-source mismatch "
             "(target: BP skin fibroblasts; TableS111b)", fontsize=12, y=1.1)
fig.text(0.5, -0.02,
         "Per-cell calibration (CCC) degrades from matched (0.41-0.59) to cross-disease "
         "(0.38-0.40) and collapses on cross-compartment mismatch (~0), while DecontX removes\n"
         "85-100% of a matched/cross-disease keratin source but only 9-21% of an immune source. "
         "SoupX is conservative throughout. Two implementation seeds per bar (TableS111).",
         ha="center", fontsize=8.2, color="#455a64")
fig.tight_layout()
fig.savefig(OUT, dpi=200, bbox_inches="tight", facecolor="white")
print("wrote", OUT)
