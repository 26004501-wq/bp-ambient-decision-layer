# Field-reanalysis paper figures F2 + F3 (rerunnable: reads the verdict table
# and contamination companions, so re-running after new cohorts updates them).
#
# FigF2: verdict map - one row per claim (grouped by cohort), columns =
#   raw significance, DecontX verdict, SoupX verdict, CCS, gate class color.
# FigF3: cross-disease pattern - (a) verdict distribution fibroblast vs
#   keratinocyte claims; (b) per-cohort mean ambient (lesion vs control).
#
# Output: 05_report/field_figures/FigF2_verdict_map.png, FigF3_pattern.png

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import os

ROOT = r"D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
TAB = os.path.join(ROOT, "05_report/tables")
OUT = os.path.join(ROOT, "05_report/field_figures")
os.makedirs(OUT, exist_ok=True)

v2 = os.path.join(TAB, "TableS85_field_reanalysis_gene_verdicts_v2.csv")
main = os.path.join(TAB, "TableS85_field_reanalysis_gene_verdicts.csv")
src = v2 if os.path.exists(v2) else main
s85 = pd.read_csv(src)
print(f"claims: {len(s85)} (source: {os.path.basename(src)})")


def bucket(r):
    g = str(r.gate_class)
    if "not-gated-celltype" in g: return "outside scope"
    if "not-gateable" in g and "normalized" in g: return "not gateable (transformed deposit)"
    if "not-reproducible" in g: return "not reproducible (step 0)"
    if "category-gate: robust" in g: return "robust (category)"
    if "category-gate: borderline" in g: return "borderline (category)"
    if "category-gate: tool-dependent" in g: return "tool-dependent (category)"
    if "FAILS" in g or "category-gate: fails" in g: return "fails (category)"
    if g == "robust" or g.startswith("robust"): return "robust"
    if "tool-specific" in g: return "tool-specific"
    return "other"


s85["bucket"] = s85.apply(bucket, axis=1)
ORDER = ["robust", "robust (category)", "borderline (category)", "tool-specific",
         "tool-dependent (category)", "fails (category)", "not reproducible (step 0)",
         "not gateable (transformed deposit)", "outside scope", "other"]
COLORS = {
    "robust": "#2e7d32", "robust (category)": "#66bb6a",
    "borderline (category)": "#ffb300",
    "tool-specific": "#ef6c00", "tool-dependent (category)": "#f29b38",
    "fails (category)": "#b71c1c",
    "not reproducible (step 0)": "#9e9e9e",
    "not gateable (transformed deposit)": "#7e57c2",
    "outside scope": "#bdbdbd", "other": "#eceff1"}

# cohort short label per source string
def cohort_label(s):
    s = str(s)
    if "Liu" in s: return "BP (Liu 2024)"
    if "Gao" in s: return "PSO (Gao 2021)"
    if "He 2020" in s: return "AD (He 2020)"
    if "Rojahn" in s: return "AD (Rojahn 2020)"
    if "Kersh" in s: return "LP (Kersh 2024)"
    if "Kim" in s and "replication" in s: return "HS replication (S09+S10)"
    if "Kim" in s: return "HS (Kim 2023)"
    if "Zheng" in s: return "SCLE (Zheng 2022)"
    if "Hughes" in s: return "PSO (Hughes 2020)"
    return s[:24]

s85["cohort"] = s85.source.map(cohort_label)
cohorts = list(dict.fromkeys(s85.cohort))
s85["cohort"] = pd.Categorical(s85.cohort, categories=cohorts, ordered=True)
s85 = s85.sort_values(["cohort", "claim_id"]).reset_index(drop=True)

# ---------------- FigF2: verdict map ----------------
n = len(s85)
fig, ax = plt.subplots(figsize=(11, max(7, 0.30 * n + 1.6)))
ax.set_xlim(0, 10.6)
ax.set_ylim(-0.6, n + 0.4)
ax.invert_yaxis()

dx_col, sx_col, ccs_col = [], [], []
for _, r in s85.iterrows():
    if pd.notna(r.decontx_padj):
        dx_col.append("#2e7d32" if r.decontx_padj < 0.05 else "#ef5350")
    elif str(r.decontx_verdict).startswith("ABSENT") or "ABSENT" in str(r.decontx_verdict):
        dx_col.append("#4e342e")
    elif str(r.decontx_verdict) == "n/a" or pd.isna(r.decontx_padj):
        dx_col.append("#eceff1")
    else:
        dx_col.append("#eceff1")
    if pd.notna(r.soupx_padj):
        sx_col.append("#2e7d32" if r.soupx_padj < 0.05 else "#ef5350")
    elif "ABSENT" in str(r.decontx_verdict) and pd.isna(r.soupx_padj) and r.raw_significant:
        sx_col.append("#26a69a")
    else:
        sx_col.append("#eceff1")
    ccs_col.append("#2e7d32" if r.CCS == 1 else ("#ffb300" if r.CCS == 0.5 else ("#b71c1c" if r.CCS == 0 else "#eceff1")))

prev_coh = None
ylabels = []
for i, (_, r) in enumerate(s85.iterrows()):
    if r.cohort != prev_coh:
        ax.text(0.15, i - 0.42, r.cohort, fontsize=8.6, fontweight="bold", color="#37474f")
        ax.axhline(i - 0.62, color="#cfd8dc", lw=0.7)
        prev_coh = r.cohort
    ax.add_patch(plt.Rectangle((0.15, i - 0.38), 4.5, 0.76, facecolor=COLORS[r.bucket], edgecolor="white", lw=0.6))
    ax.text(0.3, i, f"{r.claim_id}  {r.claimed_gene} ({r.our_celltype[:4]})", fontsize=7.2, va="center",
            color="white" if r.bucket in ("robust", "tool-specific", "not reproducible (step 0)", "fails (category)") else "#263238")
    for j, col in enumerate([dx_col[i], sx_col[i], ccs_col[i]]):
        ax.add_patch(plt.Rectangle((4.9 + j * 1.28, i - 0.38), 1.2, 0.76, facecolor=col, edgecolor="white", lw=0.6))
    ax.text(9.0, i, r.bucket.replace(" (category)", "*").replace(" (transformed deposit)", "†").replace(" (step 0)", "¹"),
            fontsize=6.8, va="center", color="#37474f")

for j, h in enumerate(["DecontX", "SoupX", "CCS"]):
    ax.text(4.9 + j * 1.28 + 0.6, -0.55, h, fontsize=8, ha="center", fontweight="bold")
ax.text(9.0, -0.55, "verdict", fontsize=8, fontweight="bold")
ax.axis("off")
legend_items = [Patch(facecolor=COLORS[k], label=k.replace(" (category)", "*").replace(" (transformed deposit)", "†").replace(" (step 0)", "¹"))
                for k in ORDER if k in s85.bucket.values]
ax.legend(handles=legend_items, loc="lower right", fontsize=7, frameon=False, ncol=2,
          bbox_to_anchor=(1.02, -0.02))
ax.set_title(f"Fig F2. Corrector-consistency verdict map of {len(s85)} published claims "
             f"(dark green = retained at FDR<0.05; red = lost; brown = erased from universe)", fontsize=9.5, loc="left")
fig.tight_layout()
fig.savefig(os.path.join(OUT, "FigF2_verdict_map.png"), dpi=170, bbox_inches="tight")
plt.close(fig)
print("FigF2 saved:", len(s85), "claims")

# ---------------- FigF3: cross-disease pattern ----------------
fig, axes = plt.subplots(1, 2, figsize=(13, 5.4))
ax = axes[0]
groups = {"Fibroblast": s85[s85.our_celltype.str.startswith("Fibro")],
          "Keratinocyte": s85[s85.our_celltype.str.startswith("Kera")]}
cats = ["robust", "robust (category)", "borderline (category)", "tool-specific",
        "tool-dependent (category)", "fails (category)", "not reproducible (step 0)",
        "not gateable (transformed deposit)", "outside scope"]
bottoms = np.zeros(2)
for k in cats:
    vals = [sum(groups[g].bucket == k) for g in groups]
    if sum(vals) == 0: continue
    ax.barh(list(groups.keys()), vals, left=bottoms, color=COLORS[k], edgecolor="white", label=k.replace(" (category)", "*"))
    for gi, v in enumerate(vals):
        if v > 0:
            ax.text(bottoms[gi] + v / 2, gi, str(v), ha="center", va="center", fontsize=9,
                    color="white" if k in ("robust", "tool-specific", "not reproducible (step 0)") else "#263238")
    bottoms += np.array(vals)
ax.set_xlabel("number of claims")
ax.set_title("(a) Verdict distribution by claimed cell type", fontsize=10, loc="left")
ax.legend(fontsize=7, frameon=False, loc="lower right")
ax.invert_yaxis()

ax = axes[1]
# ambient companion tables (cohort, celltype, group, mean_contamination)
amb_rows = []
amb_files = [
    ("S07 AD (GSE328048)*", "TableS93_field_s07_contamination.csv"),
    ("S08 HS (Kim 2023)", "TableS88_field_s08_contamination.csv"),
    ("S09+S10 HS repl.", "TableS92_field_s09s10_contamination.csv"),
    ("S12 LP (Kersh 2024)", "TableS87_field_s12_contamination.csv"),
    ("S13 SCLE (Zheng 2022)", "TableS89_field_s13_contamination.csv"),
    ("S06 PSO (Hughes 2020)", "TableS91_field_s06_contamination.csv"),
]
for label, f in amb_files:
    p = os.path.join(TAB, f)
    if not os.path.exists(p): continue
    d = pd.read_csv(p)
    d = d[d.celltype.isin(["Keratinocyte", "Fibroblast"])]
    for _, r in d.iterrows():
        amb_rows.append((label, r.celltype, r.group, r.mean_contamination, r.n))
amb = pd.DataFrame(amb_rows, columns=["cohort", "celltype", "group", "contam", "n"])
labels, ker_ls, ker_hc, fib_ls, fib_hc = [], [], [], [], []
for coh, g in amb.groupby("cohort", sort=False):
    labels.append(coh)
    kl = g[(g.celltype == "Keratinocyte") & (~g.group.isin(["HC", "unaffected", "H", "PBMC"]))]
    kh = g[(g.celltype == "Keratinocyte") & (g.group.isin(["HC", "unaffected", "H"]))]
    fl = g[(g.celltype == "Fibroblast") & (~g.group.isin(["HC", "unaffected", "H", "PBMC"]))]
    fh = g[(g.celltype == "Fibroblast") & (g.group.isin(["HC", "unaffected", "H"]))]
    ker_ls.append(kl.contam.mean() if len(kl) else np.nan)
    ker_hc.append(kh.contam.mean() if len(kh) else np.nan)
    fib_ls.append(fl.contam.mean() if len(fl) else np.nan)
    fib_hc.append(fh.contam.mean() if len(fh) else np.nan)
x = np.arange(len(labels)); w = 0.2
ax.bar(x - 1.5 * w, ker_ls, w, color="#ef6c00", label="keratinocyte lesion")
ax.bar(x - 0.5 * w, ker_hc, w, color="#ffcc80", label="keratinocyte control")
ax.bar(x + 0.5 * w, fib_ls, w, color="#2e7d32", label="fibroblast lesion")
ax.bar(x + 1.5 * w, fib_hc, w, color="#a5d6a7", label="fibroblast control")
ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=8, rotation=20, ha="right")
ax.set_ylabel("mean DecontX contamination")
ax.set_title("(b) Lesional vs control ambient by cell type", fontsize=10, loc="left")
ax.legend(fontsize=7.5, frameon=False)
ax.set_ylim(0, 0.85)
fig.suptitle("Fig F3. Cross-disease corrector-consistency pattern", fontsize=11, x=0.01, ha="left")
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(os.path.join(OUT, "FigF3_pattern.png"), dpi=170, bbox_inches="tight")
plt.close(fig)
print("FigF3 saved; ambient cohorts:", len(labels))