#!/usr/bin/env python3
"""Figures for the P3 network layer.

FigF7  activity layer: (a) algorithm concordance (median Spearman per method
       pair, PROGENy vs DoRothEA, by corrector); (b) activity-level CCS
       consensus verdicts per resource x disease.
FigF8  network evidence: (a) intercellular roles / partner counts of claim
       genes coloured by gate verdict; (b) PPI degree vs myeloid-neighbour
       fraction; (c) degree-matched myeloid-neighbourhood enrichment.
FigF9  multi-omics priority: top candidates with their evidence layers.
"""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project")
TAB = ROOT / "05_report/tables"
OUT = ROOT / "05_report/field_figures"
plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "axes.titleweight": "bold"})

def load(p):
    with open(p, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))

# ---------------------------------------------------------------- FigF7
con = load(TAB / "TableS102_network_algorithm_concordance.csv")
ccs = load(TAB / "TableS101b_activity_consensus_rawsig_only.csv")

fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.4))

ax = axes[0]
pairs = sorted({(r["method_a"], r["method_b"]) for r in con})
res = ["PROGENy", "DoRothEA"]
colors = {"raw": "#7f8c9a", "DecontX": "#e0a458", "SoupX": "#c0392b"}
width = 0.26
x = np.arange(len(pairs))
for k, cor in enumerate(["raw", "DecontX", "SoupX"]):
    for j, rs in enumerate(res):
        vals = []
        for a, b in pairs:
            v = [float(r["spearman_rho"]) for r in con
                 if r["method_a"] == a and r["method_b"] == b and r["corrector"] == cor
                 and r["resource"] == rs]
            vals.append(np.median(v) if v else np.nan)
        off = (k - 1) * width + (j - 0.5) * width * 0.9
        ax.bar(x + off, vals, width * 0.85, label=f"{cor} / {rs}",
               color=colors[cor], alpha=1.0 if rs == "PROGENy" else 0.45,
               edgecolor="white", linewidth=0.4)
ax.set_xticks(x)
ax.set_xticklabels([f"{a}\nvs\n{b}" for a, b in pairs], fontsize=7)
ax.set_ylabel("median Spearman rho of activity scores")
ax.set_ylim(0, 1.02)
ax.axhline(0.8, color="#999999", lw=0.8, ls="--")
ax.set_title("(a) Algorithm concordance of activity inference\n(pathway level agrees far better than regulon level)", fontsize=9.5)
ax.legend(frameon=False, fontsize=6.5, ncol=3)
ax.spines[["top", "right"]].set_visible(False)

ax = axes[1]
# dedupe to one row per (disease, lineage, resource, source) -- TableS101 repeats
# the consensus once per method, so counting rows would inflate the bars ~5x
# relative to the 99/36/73 and 25/3/8 numbers quoted in the manuscripts.
seen = {}
for r in ccs:
    seen[(r["disease"], r["lineage"], r["resource"], r["source"])] = (
        r["resource"], r["disease"], r.get("consensus"))
dedup = list(seen.values())
keys = sorted({(rs, dis) for rs, dis, _ in dedup})
order = ["robust", "tool-dependent", "erased"]
cols = {"robust": "#2e7d5b", "tool-dependent": "#e0a458", "erased": "#b03a2e"}
bottom = np.zeros(len(keys))
for v in order:
    vals = []
    for rs, dis in keys:
        n = sum(1 for r_, d_, c_ in dedup if r_ == rs and d_ == dis and c_ == v)
        vals.append(n)
    ax.bar(range(len(keys)), vals, bottom=bottom, color=cols[v], label=v,
           edgecolor="white", linewidth=0.4)
    bottom += np.array(vals, dtype=float)
ax.set_xticks(range(len(keys)))
ax.set_xticklabels([f"{rs}\n{dis}" for rs, dis in keys], fontsize=7.5)
ax.set_ylabel("regulons / pathways\n(one row per disease x lineage x source)")
ax.set_title("(b) Activity-level verdicts under the dual-corrector gate\n"
             "raw-significant units only; step-0 units excluded (70 DoRothEA / 5 PROGENy)", fontsize=9.5)
ax.legend(frameon=False, fontsize=8)
ax.spines[["top", "right"]].set_visible(False)

fig.tight_layout()
fig.savefig(OUT / "FigF7_network_activity_grid.png", dpi=200)
plt.close(fig)
print("FigF7 saved")

# ---------------------------------------------------------------- FigF8
lr = load(TAB / "TableS104_claim_lr_evidence.csv")
ppi = load(TAB / "TableS105_claim_ppi_stats.csv")
mye = load(TAB / "TableS106_myeloid_neighborhood_enrichment.csv")

fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))

# (a) partner counts coloured by verdict class
ax = axes[0]
vc = {"robust": "#2e7d5b", "tool-specific": "#e0a458", "erased": "#b03a2e",
      "not-reproducible": "#9aa5ad"}
def vclass(g):
    g = g.lower()
    if "robust" in g: return "robust"
    if "tool" in g: return "tool-specific"
    if "erased" in g: return "erased"
    return "not-reproducible"
genes = sorted({r["gene"] for r in lr})
# FIX(2026-12-17, audit v4 m3): a gene can carry several claim rows with
# different verdicts. Colour by the strongest verdict across its rows, not
# the first row (which rendered TNFRSF12A/CXCL9 etc. as not-reproducible grey
# even though the paper discusses their robust verdict). Secreted is written
# as TRUE/FALSE/no_annotation in TableS104, so the old == "True" test was
# always False and the "S" marker never appeared.
rank = {"not-reproducible": 0, "erased": 1, "tool-specific": 2, "robust": 3}
rows = []
for g in genes:
    rs = [r for r in lr if r["gene"] == g]
    best = max((vclass(r["gate_class"]) for r in rs), key=lambda c: rank[c])
    secreted = any(str(r["secreted"]).strip().upper() == "TRUE" for r in rs)
    rows.append((g, max(int(r["n_partners"] or 0) for r in rs), best, secreted))
rows.sort(key=lambda t: -t[1])
rows = rows[:18]
xs = np.arange(len(rows))
ax.bar(xs, [r[1] for r in rows],
       color=[vc[r[2]] for r in rows], edgecolor="white", linewidth=0.4)
for i, r in enumerate(rows):
    if r[3]:
        ax.text(i, r[1] + 1.2, "S", ha="center", fontsize=6.5, color="#555555")
ax.set_xticks(xs)
ax.set_xticklabels([r[0] for r in rows], rotation=70, fontsize=7, ha="right")
ax.set_ylabel("annotated intercellular partners")
ax.set_title("(a) Intercellular-communication annotation of claim genes\n(S = secreted; colour = gate verdict)", fontsize=9.5)
ax.spines[["top", "right"]].set_visible(False)

# (b) PPI degree vs myeloid neighbour fraction
ax = axes[1]
pts = [(int(r["degree"]), float(r["myeloid_neighbor_frac"]), r["gene"])
       for r in ppi if r["in_ppi"] == "TRUE" and r["degree"] and r["myeloid_neighbor_frac"]]
for d, f, g in pts:
    ax.scatter(d, f, s=26, color="#3d6fa5", alpha=0.8, edgecolor="white", linewidth=0.4)
    if f > 0.015 or d > 200:
        ax.text(d, f, g, fontsize=6.5, va="bottom", ha="center")
ax.set_xlabel("PPI degree (OmniPath)")
ax.set_ylabel("fraction of neighbours in myeloid marker set")
ax.set_title("(b) PPI neighbourhood of claim genes", fontsize=9.5)
ax.spines[["top", "right"]].set_visible(False)

# (c) degree-matched enrichment
ax = axes[2]
mye_sorted = sorted(mye, key=lambda r: float(r["p_empirical"]))
xs = np.arange(len(mye_sorted))
ax.bar(xs - 0.18, [float(r["observed_myeloid_frac"]) for r in mye_sorted], 0.36,
       label="observed", color="#3d6fa5", edgecolor="white", linewidth=0.4)
ax.bar(xs + 0.18, [float(r["null_mean_frac"]) for r in mye_sorted], 0.36,
       label="degree-matched null", color="#c9ccd1", edgecolor="white", linewidth=0.4)
for i, r in enumerate(mye_sorted):
    ax.text(i, max(float(r["observed_myeloid_frac"]), float(r["null_mean_frac"])) + 0.002,
            f"p={r['p_empirical']}", ha="center", fontsize=6.5)
ax.set_xticks(xs)
ax.set_xticklabels([r["gene"] for r in mye_sorted], rotation=55, fontsize=7.5, ha="right")
ax.set_ylabel("myeloid-marker fraction of first neighbours")
ax.set_title("(c) Myeloid-neighbourhood test (2000 degree-matched perms)\nS100A8/A9, TNFSF12 enriched; LYZ: 0 myeloid neighbours", fontsize=9)
ax.legend(frameon=False, fontsize=7.5)
ax.spines[["top", "right"]].set_visible(False)

fig.tight_layout()
fig.savefig(OUT / "FigF8_network_evidence_layer.png", dpi=200)
plt.close(fig)
print("FigF8 saved")

# ---------------------------------------------------------------- FigF9
pri = load(TAB / "TableS108_candidate_prioritization.csv")
pri = sorted(pri, key=lambda r: (-int(r["priority_score"]), r["claim_id"]))[:14]
layers = ["published_robust", "unclaimed_robust", "lr_annotated", "ppi_hub",
          "tf_or_pathway_target", "bulk_fdr_lt_005", "gwas_bonferroni",
          "gwas_suggestive", "myeloid_probe_sig"]
lcol = {"published_robust": "#2e7d5b", "unclaimed_robust": "#7fb069",
        "lr_annotated": "#3d6fa5", "ppi_hub": "#6f8fb8",
        "tf_or_pathway_target": "#b07cc6", "bulk_fdr_lt_005": "#e0a458",
        "gwas_bonferroni": "#c0392b", "gwas_suggestive": "#e8b4b8",
        "myeloid_probe_sig": "#8c6d53"}
fig, ax = plt.subplots(figsize=(10.5, 4.6))
xs = np.arange(len(pri))
bottom = np.zeros(len(pri))
for L in layers:
    vals = np.array([1.0 if L in r["evidence_layers"].split(";") else 0.0 for r in pri])
    if vals.sum() == 0:
        continue
    ax.bar(xs, vals, bottom=bottom, color=lcol[L], label=L, edgecolor="white", linewidth=0.4)
    bottom += vals
ax.set_xticks(xs)
ax.set_xticklabels([f"{r['gene']}\n({r['claim_id']})" for r in pri], rotation=55, fontsize=7.5, ha="right")
# FIX(2026-12-17, audit v4 m4): the stacked bar height was the number of
# evidence layers, not the priority score, so a reader could not recover the
# composite score the legend describes. Annotate the actual priority_score at
# each bar top (the stack height) and rename the axis accordingly.
for xi, r in zip(xs, pri):
    ax.text(xi, bottom[xi] + 0.12, f"score {r['priority_score']}",
            ha="center", va="bottom", fontsize=6.5, color="#333333", fontweight="bold")
ax.set_ylabel("evidence layers present (stacked; label = priority score)")
ax.set_title("Multi-omics priority of gated claims (explicit heuristic, not a statistic)\n"
             "weights (TableS108b): published robust +3 | unclaimed robust +1 | tool-dep 0 | erased -1 | step-0 -1 | ungatable 0 | category 0\n"
             "LR annotated +1 | PPI hub +1 | TF/pathway +1 | bulk FDR<0.05 +1 | GWAS Bonferroni +2 | GWAS suggestive +1 | myeloid probe +1",
             fontsize=8)
ax.legend(frameon=False, fontsize=7, ncol=3, loc="upper right")
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(OUT / "FigF9_multiomics_priority.png", dpi=200)
plt.close(fig)
print("FigF9 saved")
