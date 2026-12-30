#!/usr/bin/env python3
"""FigF15: practical clinical decision flowchart (zero new data).

Counterpart of Martínez-de-Morentin et al., Nature Methods 2026 Fig6
("Practical decision tree for selecting a segmentation tool"): the endpoint of
an audit is a decision tree, not a ranking. Every branch condition is an
existing real criterion from the manuscript and its derived tables, so the
flowchart reorganises evidence rather than adding any new result.
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

ROOT = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project")
OUT = ROOT / "05_report/field_figures/FigF15_clinical_decision_flowchart.png"

plt.rcParams.update({"font.family": "DejaVu Sans"})
BLUE = "#2b6cb0"
DARK = "#1a365d"
ORANGE = "#e8871a"
RED = "#c62828"
GREEN = "#2e7d32"
GREY = "#4a5568"
LIGHT_BLUE = "#ebf4ff"
LIGHT_ORANGE = "#fff3e0"
LIGHT_RED = "#ffebee"
LIGHT_GREEN = "#e8f5e9"
LIGHT_GREY = "#f5f7fa"

fig, ax = plt.subplots(figsize=(11.5, 9.4))
ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.axis("off")


def box(x, y, w, h, text, fc, ec, tc=DARK, fs=8.6, bold=False, lw=1.4):
    p = FancyBboxPatch(
        (x, y - h / 2), w, h,
        boxstyle="round,pad=0.006,rounding_size=0.012",
        facecolor=fc, edgecolor=ec, linewidth=lw,
    )
    ax.add_patch(p)
    ax.text(
        x + w / 2, y, text, ha="center", va="center",
        fontsize=fs, color=tc,
        fontweight="bold" if bold else "normal",
        linespacing=1.28,
    )


def arrow(x1, y1, x2, y2, label="", lx=None, ly=None, color=GREY):
    a = FancyArrowPatch(
        (x1, y1), (x2, y2),
        arrowstyle="-|>",
        color=color, linewidth=1.4,
        mutation_scale=9,
        connectionstyle="arc3,rad=0",
    )
    ax.add_patch(a)
    if label:
        ax.text(
            lx if lx is not None else (x1 + x2) / 2,
            ly if ly is not None else (y1 + y2) / 2,
            label, fontsize=7.4, fontweight="bold", color=color,
            ha="center", va="center",
            bbox=dict(facecolor="white", edgecolor="none", pad=0.5, alpha=0.9),
        )


LX, LW = 0.03, 0.53      # main trunk left box
RX, RW = 0.62, 0.35      # right exit box
H = 0.075

# Title
ax.text(0.5, 0.985, "From a published single-cell claim to a validation decision",
        ha="center", va="center", fontsize=12.5, fontweight="bold", color=DARK)
ax.text(0.5, 0.955,
        "Decision-layer reporting protocol — prospective decision rule for inflammatory-skin droplet scRNA-seq\n"
        "T1/T3/T4 exits match TableS121 decision tiers; \"HOLD\" marks disposition pending power or orthogonal evidence (not a ledger re-labelling)",
        ha="center", va="center", fontsize=7.8, color=GREY, style="italic", linespacing=1.2)

# Entry
box(LX + 0.06, 0.885, LW - 0.12, 0.050,
    "A published claim: \"gene X is specifically elevated in cell type Y\"",
    LIGHT_BLUE, BLUE, fs=9.0, bold=True)
arrow(0.295, 0.860, 0.295, 0.836, color=BLUE)

# Q1
box(LX, 0.795, LW, H,
    "Q1 (Data / Q3 repeat)  Can the gate run at all?\n"
    "raw or filtered droplet matrix + coarse lineage; sufficient patient n",
    LIGHT_BLUE, BLUE, fs=8.5, bold=True)
box(RX, 0.795, RW, H,
    "T4  NOT GATEABLE\n"
    "transformed / FACS / spot, or\nno usable labels — state why (field R6)",
    LIGHT_GREY, GREY, fs=8.1)
arrow(LX + LW, 0.795, RX, 0.795, "NO", color=GREY)
arrow(0.295, 0.795 - H / 2, 0.295, 0.671, "YES", color=GREEN)

# Q2
box(LX, 0.63, LW, H,
    "Q2 (Specificity)  Does the call survive >=2 applicable correctors?\n"
    "dual-corrector concordance (CCS = 1, bootstrap CI); counts intact",
    LIGHT_BLUE, BLUE, fs=8.5, bold=True)
box(RX, 0.63, RW, H,
    "T3  DO NOT ADVANCE AS STATED\n"
    "single-corrector or erased call\n(e.g. fibroblast S100A8/A9)",
    LIGHT_RED, RED, fs=8.1)
arrow(LX + LW, 0.63, RX, 0.63, "NO", color=RED)
arrow(0.295, 0.63 - H / 2, 0.295, 0.506, "YES", color=GREEN)

# Q3
box(LX, 0.465, LW, H,
    "Q3 (Power)  Is the cohort in the interpretable operating range?\n"
    "8+ HC libraries and raw-significant base n >=500 (span collapsed)",
    LIGHT_BLUE, BLUE, fs=8.5, bold=True)
box(RX, 0.465, RW, H,
    "HOLD — borderline-flip lottery\n"
    "retention span up to 0.85 at 7 libraries;\n"
    "report base n + sample sizes, do not headline",
    LIGHT_ORANGE, ORANGE, fs=8.0)
arrow(LX + LW, 0.465, RX, 0.465, "NO", color=ORANGE)
arrow(0.295, 0.465 - H / 2, 0.295, 0.341, "YES", color=GREEN)

# Q4
box(LX, 0.30, LW, H,
    "Q4 (Source / Q2 locate)  Soup-matched and reference-compatible?\n"
    "valid calibration rho; HPA lineage compatible; not myeloid-pointing",
    LIGHT_BLUE, BLUE, fs=8.5, bold=True)
box(RX, 0.30, RW, H,
    "HOLD — need orthogonal attribution\n"
    "L4-discordant / myeloid reference\n(e.g. CXCL9/CXCL10, IL24; TableS123 C)",
    LIGHT_ORANGE, ORANGE, fs=8.0)
arrow(LX + LW, 0.30, RX, 0.30, "NO", color=ORANGE)
arrow(0.295, 0.30 - H / 2, 0.295, 0.176, "YES", color=GREEN)

# T1 exit (full width so the three-line action list stays inside the box)
box(0.03, 0.135, 0.94, 0.084,
    "T1  VALIDATE CANDIDATE (stratified by disease & lineage, TableS123)\n"
    "Patient-level effect + FDR + n; RNAscope / protein localisation for cell-of-origin;\n"
    "carry the evidence-ceiling tag and the \"necessary but insufficient\" caveat",
    LIGHT_GREEN, GREEN, fs=8.4, bold=True, lw=1.8)

# Footer honesty band (three short lines to stay inside the box)
box(0.02, 0.040, 0.96, 0.070,
    "Honesty anchor: 15 / 58 claims reach T1; only CCL26 (C05) & TNC (C06) are simultaneously\n"
    "BP + fibroblast + published + HPA-consistent (both Liu 2024 — hypothesis-anchors, not novel targets).\n"
    "TableS123 stratifies all 15 T1 claims; TableS124 gives the 14-item checklist. No diagnostic / prognostic / therapeutic claim.",
    "#fffde7", "#c9a227", tc="#5d4b00", fs=7.3)

fig.savefig(OUT, dpi=200, bbox_inches="tight", facecolor="white")
print("wrote", OUT)
