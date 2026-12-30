#!/usr/bin/env python3
"""FigF14: power- and calibration-aware decision operating surface.

Three panels, all from real derived tables (no new data):
  A. Power axis (TableS120b, from TableS79): retention range vs raw-significant
     base n across exhaustive downsampling draws; the 7-library fibroblast
     "borderline-flip lottery" collapses to a point at 13 libraries.
  B. Calibration axis (TableS120b, from TableS66): SoupX rho vs retention and
     S100A8/A9 LFC amplification, decomposing corrector discordance into a
     calibration parameter rather than an absolute-truth disagreement.
  C. Denominator sensitivity (TableS120): CCS shift between raw-only unified
     and 3-arm intersection universes vs raw-significant base n.
"""
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project")
TAB = ROOT / "05_report/tables"
OUT = ROOT / "05_report/field_figures/FigF14_decision_operating_surface.png"

t120 = pd.read_csv(TAB / "TableS120_operating_surface_by_cohort.csv")
t120b = pd.read_csv(TAB / "TableS120b_power_calibration_surface.csv")

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9.0})
BLUE, ORANGE, RED, GREEN = "#2b6cb0", "#e8871a", "#c62828", "#2e7d32"
fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.4))

# ---- Panel A: power axis -------------------------------------------------
ax = axes[0]
pow_df = t120b.loc[t120b["axis"] == "power"].copy()
for ct, col, mk in [("Fibroblast", RED, "o"), ("Keratinocyte", BLUE, "s")]:
    g = pow_df.loc[pow_df["celltype"] == ct].sort_values("median_raw_sig")
    ax.plot(g["median_raw_sig"], g["mean_retention"], "-", color=col, lw=1.4, label=ct)
    ax.vlines(g["median_raw_sig"], g["min_retention"], g["max_retention"],
              color=col, lw=2.4, alpha=0.85)
    ax.scatter(g["median_raw_sig"], g["mean_retention"], color=col,
               marker=mk, s=44, zorder=4)
# annotate only the Fibroblast span, with horizontal offsets to avoid crowding
gf = pow_df.loc[pow_df["celltype"] == "Fibroblast"].sort_values("median_raw_sig")
dx_map = {"4 BP vs 3 HC": -160, "5 BP vs 3 HC": 470, "4 BP vs 8 HC": -60, "5 BP vs 8 HC": 190}
y_map = {"4 BP vs 3 HC": 1.10, "5 BP vs 3 HC": 1.18, "4 BP vs 8 HC": 0.68, "5 BP vs 8 HC": 0.60}
for _, r in gf.iterrows():
    ax.text(r["median_raw_sig"] + dx_map[r["design"]], y_map[r["design"]],
            f"{r['design']}\nspan={r['span_retention']:.2f}",
            ha="center", va="center", fontsize=6.3, color=RED,
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=0.5))
ax.set_xlabel("Raw-significant base n (median at design)")
ax.set_ylabel("DecontX retention of raw-sig set")
ax.set_title("A  Power axis: retention span collapses with n", fontsize=10.2)
ax.set_xlim(-120, 3300)
ax.set_ylim(0.0, 1.28)
ax.legend(frameon=False, fontsize=8, loc="lower right")
ax.spines[["top", "right"]].set_visible(False)

# ---- Panel B: calibration (rho) axis ------------------------------------
ax = axes[1]
cal = t120b.loc[t120b["axis"] == "calibration_rho"].copy()
for ct, col, mk in [("Fibroblast1", RED, "o"), ("Keratinocyte1", BLUE, "s")]:
    g = cal.loc[cal["celltype"] == ct].sort_values("calibration_rho")
    ax.plot(g["calibration_rho"], g["mean_retention"], color=col,
            lw=1.6, marker=mk, ms=6, label=f"{ct.replace('1','')} retention")
    for _, r in g.iterrows():
        ax.text(r["calibration_rho"], r["mean_retention"] - 0.012,
                f"{r['mean_retention']:.3f}", ha="center", va="top",
                fontsize=6.9, color=col)
ax2 = ax.twinx()
gf = cal.loc[cal["celltype"] == "Fibroblast1"].sort_values("calibration_rho")
shifts = [float(s.split("=")[-1]) for s in gf["source"]]
ax2.plot(gf["calibration_rho"], shifts, color=ORANGE, lw=1.6, ls="--",
         marker="^", ms=6, label="Fibro S100A8/A9 |LFC| shift")
for x, sh in zip(gf["calibration_rho"], shifts):
    ax2.text(x, sh + 0.15, f"{sh:.1f}", ha="center", va="bottom",
             fontsize=6.9, color=ORANGE)
ax2.set_ylabel("S100A8/A9 max |LFC| shift vs raw", color=ORANGE)
ax2.tick_params(axis="y", colors=ORANGE)
ax2.set_ylim(-0.5, 4.9)
ax2.spines[["top"]].set_visible(False)
ax.set_xlabel("Matched SoupX rho (filtered-only calibration)")
ax.set_ylabel("Retention of raw-sig set")
ax.set_title("B  Calibration axis: rho inflates LFC, not retention", fontsize=10.2)
ax.set_ylim(0.84, 1.04)
h1, l1 = ax.get_legend_handles_labels()
h2, l2 = ax2.get_legend_handles_labels()
ax.legend(h1 + h2, l1 + l2, frameon=False, fontsize=7.0, loc="lower center",
          bbox_to_anchor=(0.5, -0.34), ncol=3)
ax.spines[["top"]].set_visible(False)

# ---- Panel C: denominator sensitivity -----------------------------------
ax = axes[2]
for _, r in t120.iterrows():
    col = RED if r["celltype"].endswith("Fibroblast") or r["celltype"] == "Fibroblast1" else BLUE
    x = r["n_raw_sig_unified"]
    y = abs(r["CCS_denominator_shift"])
    ax.scatter(x, y, color=col, s=52, zorder=4)
    short = r["cohort"].split("_")[0].replace("AD_GSE153760", "AD").replace("PSO_GSE162183", "PSO") + ":" + r["celltype"][:4]
    ax.annotate(short, (x, y), xytext=(0, 8), textcoords="offset points",
                ha="center", va="bottom", fontsize=6.3, color=col)
ax.axhline(0.02, color=GREEN, ls="--", lw=1.0)
ax.text(12, 0.026, "2 pp threshold", ha="left", va="bottom", fontsize=7.0, color=GREEN)
ax.set_xscale("log")
ax.set_xlabel("Raw-significant base n (log scale)")
ax.set_ylabel("|CCS shift: intersection − raw-only|")
ax.set_title("C  Denominator sensitivity converges with n", fontsize=10.2)
ax.set_ylim(-0.01, 0.215)
ax.spines[["top", "right"]].set_visible(False)

fig.suptitle("Decision operating surface of the dual-corrector gate (derived from Tables S70/S66/S79/S120)",
             fontsize=10.8, y=1.02)
fig.tight_layout()
OUT.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(OUT, dpi=300, bbox_inches="tight")
print("wrote", OUT, OUT.stat().st_size, "bytes")
