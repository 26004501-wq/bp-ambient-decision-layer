# DEPRECATED v10 single-figure generator. It still contains historical 14.5%/92.1%
# labels. Do NOT run. Current submission figures are produced by
# make_main_figures_v12.py from the unified-denominator numbers.
# Submission figure 1 for the ambient-RNA benchmark manuscript (JID Innovations style:
# multi-panel, 300 dpi, colour-blind-safe palette, Arial-like sans-serif).
# Panels:
#   A  study design overview (text schematic)
#   B  power-coupling of significance retention (pilot 7 vs full 13 skin libraries)
#   C  corrector dependence of gene-level verdicts (fibroblast key genes, 3 arms)
#   D  spike-in removal truth (DecontX removal fraction by spike level)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path

OUT = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project/figures/submission")
OUT.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans", "Arial"],
    "axes.titlesize": 10, "axes.labelsize": 9, "xtick.labelsize": 8,
    "ytick.labelsize": 8, "legend.fontsize": 8, "figure.dpi": 300,
    "savefig.dpi": 300, "axes.linewidth": 0.8})
C_BP, C_HC, C_DEX, C_SX, C_RAW = "#B2457B", "#3E7CB1", "#D95F02", "#1B9E77", "#757575"

fig = plt.figure(figsize=(7.2, 5.6))
gs = fig.add_gridspec(2, 2, hspace=0.42, wspace=0.30)

# ---- Panel A: design overview ------------------------------------------------
axA = fig.add_subplot(gs[0, 0]); axA.axis("off")
axA.set_title("A  Study design", loc="left", fontweight="bold")
steps = [
    "Zenodo 10924853 (33 samples)\n95,463 cells, 4 compartments",
    "QC2: scDblFinder + DecontX\nHarmony; pseudobulk per sample",
    "Benchmarks:\nretention | spike-in truth\nuncertainty | ablation | seeds",
    "Cross-checks:\nSoupX reduced mode | decoupleR\nUCell | 2 transfer cohorts",
]
colors = ["#EED9E8", "#D9E6F2", "#E4EFE2", "#F2E6D9"]
for i, (t, c) in enumerate(zip(steps, colors)):
    y = 0.90 - i * 0.245
    axA.add_patch(plt.Rectangle((0.03, y - 0.09), 0.94, 0.20, transform=axA.transAxes,
                                facecolor=c, edgecolor="none", zorder=1))
    axA.text(0.5, y, t, transform=axA.transAxes, ha="center", va="center",
             fontsize=7.3, zorder=2, linespacing=1.25)
    if i < 3:
        axA.annotate("", xy=(0.5, y - 0.145), xytext=(0.5, y - 0.085),
                     xycoords="axes fraction", arrowprops=dict(arrowstyle="-|>", lw=0.9, color="0.35"))

# ---- Panel B: power coupling --------------------------------------------------
axB = fig.add_subplot(gs[0, 1])
labels = ["Keratinocytes", "Fibroblasts"]
pilot = [92.1, 14.5]; full = [93.1, 90.8]
x = np.arange(2); w = 0.36
axB.bar(x - w/2, pilot, w, label="7 skin libraries", color=C_HC, edgecolor="white")
axB.bar(x + w/2, full, w, label="13 skin libraries", color=C_BP, edgecolor="white")
for xi, (p, f) in enumerate(zip(pilot, full)):
    axB.text(xi - w/2, p + 2, f"{p:.1f}%", ha="center", fontsize=7.5)
    axB.text(xi + w/2, f + 2, f"{f:.1f}%", ha="center", fontsize=7.5)
axB.set_xticks(x); axB.set_xticklabels(labels)
axB.set_ylabel("Significance retention (%)")
axB.set_ylim(0, 108)
axB.legend(frameon=False, loc="lower left", bbox_to_anchor=(0.0, 0.02))
axB.set_title("B  Retention is power-coupled, not a cell-type property",
              loc="left", fontweight="bold")
axB.annotate("77.6 pp gap\nin small cohort", xy=(1 + w/2, 92), xytext=(0.42, 55),
             fontsize=7, ha="center",
             arrowprops=dict(arrowstyle="-", lw=0.7, color="0.4"))

# ---- Panel C: corrector dependence --------------------------------------------
axC = fig.add_subplot(gs[1, 0])
genes = ["CCL26", "TNC", "CCL13", "IFI27", "S100A8", "S100A9"]
raw_lfc =  [5.41, 4.41, 4.14, 2.73, 4.17, 5.44]
dx_state = [4.78, 3.87, 3.41, 1.64, 0.0, 0.0]     # 0 = erased
sx_state = [5.41, 4.41, 4.14, 2.78, 4.67, 5.88]
x = np.arange(len(genes)); w = 0.26
axC.bar(x - w, raw_lfc, w, label="Raw", color=C_RAW)
axC.bar(x,     [v if v else 0.12 for v in dx_state], w, label="DecontX", color=C_DEX)
axC.bar(x + w, sx_state, w, label="SoupX (reduced)", color=C_SX)
for i, g in enumerate(genes):
    if dx_state[i] == 0:
        axC.text(i, 0.55, "erased", rotation=90, ha="center", fontsize=6.5, color=C_DEX)
axC.axhline(0, color="0.2", lw=0.8)
axC.set_xticks(x); axC.set_xticklabels(genes, rotation=45, ha="right")
axC.set_ylabel("log2FC (BP vs HC), fibroblasts")
axC.set_ylim(0, 6.9)
axC.legend(frameon=False, ncol=3, loc="upper left", fontsize=7, bbox_to_anchor=(0.0, 1.02))
axC.set_title("C  Corrector-dependent verdicts", loc="left", fontweight="bold")

# ---- Panel D: spike-in truth ---------------------------------------------------
axD = fig.add_subplot(gs[1, 1])
fracs = [5, 10, 20]
removal = [97.1, 89.5, 50.1]
est = [0.115, 0.156, 0.139]
exp = [0.107, 0.157, 0.257]
axD.plot(fracs, removal, "o-", color=C_BP, lw=1.6, label="Spiked reads removed (%)")
for fx, rm, off in zip(fracs, removal, [(6, 5), (6, 5), (-26, 8)]):
    axD.annotate(f"{rm:.1f}%", (fx, rm), textcoords="offset points", xytext=off, fontsize=7.5)
axD.set_xlabel("Spike-in level (% of target UMI)")
axD.set_ylabel("Removal (%)", color=C_BP)
axD.set_ylim(0, 112)
axD2 = axD.twinx()
axD2.plot(fracs, [e * 100 for e in exp], "s--", color="0.35", lw=1.0, ms=4,
          label="Expected contamination (%)")
axD2.plot(fracs, [e * 100 for e in est], "D-", color=C_HC, lw=1.4, ms=4,
          label="DecontX estimate (%)")
axD2.annotate("under-estimates\nat 20%", (20, 13.9), textcoords="offset points", xytext=(-8, -16), fontsize=6.8, ha="center", color=C_HC)
axD2.set_ylabel("Contamination (%)")
axD2.set_ylim(0, 30)
h1, l1 = axD.get_legend_handles_labels(); h2, l2 = axD2.get_legend_handles_labels()
axD.legend(h1 + h2, l1 + l2, frameon=False, fontsize=6.8, loc="lower left")
axD.set_title("D  Spike-in truth: effective at 5-10%, fails at 20%",
              loc="left", fontweight="bold")

for ext in ("png", "pdf", "tiff"):
    fig.savefig(OUT / f"Fig1_ambient_benchmark.{ext}", bbox_inches="tight")
print("saved:", list(p.name for p in OUT.glob("Fig1*")))
