"""Figures for the computational-reinforcement round (2026-12-17).

FigF10: leave-one-cohort-arm-out robustness of the 58-claim verdict registry.
FigF11: myeloid -> fibroblast spike-in truth standard (once TableS110 exists).
"""
from pathlib import Path
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[1]
TAB = ROOT / "05_report" / "tables"
FIG = ROOT / "05_report" / "field_figures"
FIG.mkdir(parents=True, exist_ok=True)


def fig10() -> None:
    rows = list(csv.DictReader((TAB / "TableS109_loco_claim_robustness.csv").open(encoding="utf-8")))
    arms = [r["arm_excluded"].replace("_", " ") for r in rows]
    robust = [int(r["n_robust"]) for r in rows]
    tool = [int(r["n_tool_dependent"]) for r in rows]
    erased = [int(r["n_erased"]) for r in rows]
    x = list(range(len(arms)))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), gridspec_kw={"width_ratios": [1.5, 1]})
    ax1.bar(x, robust, color="#2c7fb8", label="robust")
    ax1.bar(x, tool, bottom=robust, color="#f28e2b", label="tool-dependent")
    ax1.bar(x, erased, bottom=[a + b for a, b in zip(robust, tool)], color="#9e9e9e", label="erased")
    ax1.axhline(15, ls="--", lw=1, color="#333333", label="full registry = 15 robust")
    ax1.set_xticks(x); ax1.set_xticklabels(arms, rotation=38, ha="right", fontsize=7.5)
    ax1.set_ylabel("claims remaining after excluding one arm")
    ax1.set_title("(a) Leave-one-arm-out verdict distribution", fontsize=10)
    ax1.legend(fontsize=7.5, loc="upper right")
    ax1.spines[["top", "right"]].set_visible(False)

    delta = [float(r["delta_robust_share"]) * 100 for r in rows]
    cols = ["#c0392b" if d < 0 else "#2c7fb8" for d in delta]
    ax2.barh(x, delta, color=cols)
    ax2.axvline(0, color="#333333", lw=0.8)
    ax2.set_yticks(x); ax2.set_yticklabels(arms, fontsize=7.5)
    ax2.set_xlabel("change in robust share (percentage points)")
    ax2.set_title("(b) Max drift = 2.79 pp", fontsize=10)
    ax2.spines[["top", "right"]].set_visible(False)
    fig.suptitle("58 published-claim verdicts are not driven by a single cohort arm", fontsize=11.5)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    out = FIG / "FigF10_loco_claim_robustness.png"
    fig.savefig(out, dpi=300); plt.close(fig)
    print("wrote", out.name)


def fig11() -> None:
    p = TAB / "TableS110b_myeloid_to_fibroblast_summary.csv"
    if not p.exists():
        print("TableS110b not present; skipping FigF11")
        return
    rows = list(csv.DictReader(p.open(encoding="utf-8")))
    tools = ["DecontX", "SoupX", "scCDC"]
    colors = {"DecontX": "#f28e2b", "SoupX": "#2c7fb8", "scCDC": "#4daf7a"}
    fracs = sorted({float(r["fraction"]) for r in rows})
    metrics = ["myeloid_removal_fraction", "S100A8_removal", "keratin_retention", "housekeeping_retention"]
    fig, axes = plt.subplots(1, 4, figsize=(13.6, 3.6), sharey=False)
    x = list(range(len(fracs)))
    w = 0.26
    for ai, met in enumerate(metrics):
        ax = axes[ai]
        for ti, tool in enumerate(tools):
            vals = []
            for f in fracs:
                match = [r for r in rows if float(r["fraction"]) == f and r["tool"] == tool]
                vals.append(float(match[0][met]) if match else 0.0)
            ax.bar([xi + (ti - 1) * w for xi in x], vals, width=w, color=colors[tool], label=tool)
        ax.set_xticks(x); ax.set_xticklabels([f"{int(f*100)}%" for f in fracs])
        ax.set_ylim(-0.05, 1.08)
        ax.set_title(met.replace("_", " "), fontsize=8.5)
        ax.spines[["top", "right"]].set_visible(False)
        if ai == 0:
            ax.set_ylabel("fraction")
            ax.legend(fontsize=7)
    fig.suptitle("Myeloid -> fibroblast spike-in truth standard (mean of 2 implementation seeds)", fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.90])
    out = FIG / "FigF11_myeloid_spikein_truth.png"
    fig.savefig(out, dpi=300); plt.close(fig)
    print("wrote", out.name)


if __name__ == "__main__":
    fig10()
    fig11()
