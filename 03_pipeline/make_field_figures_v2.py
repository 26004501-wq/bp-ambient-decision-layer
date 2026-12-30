# Field-paper figures: FigF4 (S07 deepdive: per-library presence + LYZ ambient
# probe) and FigF5 (HS IL6/11/24 collapse + replication). Reads the deepdive
# tables; re-run after each pipeline refresh.

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
T = f"{ROOT}/05_report/tables/"
OUT = f"{ROOT}/05_report/field_figures/"
plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "axes.titleweight": "bold"})

# ---------------- FigF4: S07 deepdive --------------------------------------
s94 = pd.read_csv(T + "TableS94_field_s07_per_library_expression.csv")
probe = pd.read_csv(T + "TableS96_field_s07_lyz_ambient_probe.csv")
corr = pd.read_csv(T + "TableS96b_field_s07_lyz_probe_correlations.csv")

fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
order = ["Control", "Nonles", "Les"]
palette = {"Control": "#7f8c9a", "Nonles": "#e0a458", "Les": "#c0392b"}

# (a) TNFRSF12A per-library, fibroblast
ax = axes[0]
d = s94[(s94.gene == "TNFRSF12A") & (s94.celltype == "Fibroblast")]
for i, g in enumerate(order):
    sub = d[d.group == g]
    ax.scatter([i + np.random.uniform(-0.13, 0.13, len(sub))], sub.mean_raw_log1p,
               s=16, color=palette[g], alpha=0.75, edgecolor="white", linewidth=0.4)
    ax.hlines(sub.mean_raw_log1p.median(), i - 0.22, i + 0.22, color="black", lw=1.6, zorder=5)
ax.set_xticks(range(3)); ax.set_xticklabels(order)
ax.set_ylabel("TNFRSF12A mean log1p (fibroblasts)")
n_les = int((d[d.group == "Les"].mean_raw_log1p > 0.05).sum())
n_les_all = int(len(d[d.group == "Les"]))
ax.set_title(f"(a) TNFRSF12A per-library (fib)\n{n_les}/{n_les_all} Les libraries expressing", fontsize=9)
ax.spines[["top", "right"]].set_visible(False)

# (b) APOD per-library, fibroblast (dilution signature check)
ax = axes[1]
d = s94[(s94.gene == "APOD") & (s94.celltype == "Fibroblast")]
for i, g in enumerate(order):
    sub = d[d.group == g]
    ax.scatter([i + np.random.uniform(-0.13, 0.13, len(sub))], sub.mean_raw_log1p,
               s=16, color=palette[g], alpha=0.75, edgecolor="white", linewidth=0.4)
    ax.hlines(sub.mean_raw_log1p.median(), i - 0.22, i + 0.22, color="black", lw=1.6, zorder=5)
ax.set_xticks(range(3)); ax.set_xticklabels(order)
ax.set_ylabel("APOD mean log1p (fibroblasts)")
n_les2 = int((d[d.group == "Les"].mean_raw_log1p > 0.05).sum())
ax.set_title(f"(b) APOD per-library (fib)\n{n_les2}/{n_les_all} Les expressing; not differential", fontsize=9)
ax.spines[["top", "right"]].set_visible(False)

# (c) LYZ ambient probe scatter
ax = axes[2]
r1 = corr.iloc[0]
for g in order:
    sub = probe[probe.group == g]
    ax.scatter(sub.immune_frac, sub.fib_lyz_mean, s=18, color=palette[g],
               alpha=0.8, edgecolor="white", linewidth=0.4, label=g)
ax.set_xlabel("myeloid fraction per library")
ax.set_ylabel("LYZ mean log1p (fibroblasts)")
ax.set_title(f"(c) fibroblast LYZ vs myeloid fraction\nrho={r1.spearman_rho}, p={r1.p_value:.1e}", fontsize=9)
ax.legend(frameon=False, fontsize=8)
ax.spines[["top", "right"]].set_visible(False)

fig.tight_layout(w_pad=2.2)
fig.savefig(OUT + "FigF4_s07_deepdive.png", dpi=200)
plt.close(fig)
print("FigF4 saved")

# ---------------- FigF5: HS collapse + replication --------------------------
s88 = pd.read_csv(T + "TableS88_field_s08_gse220116_gate.csv")
s92 = pd.read_csv(T + "TableS92_field_s09s10_hs_replication.csv")
genes = ["IL6", "IL11", "IL24"]
# DecontX lfc values for discovery cohort from gate table notes: parse from TableS88 note
def dx_lfc_from_note(row):
    import re
    m = re.search(r"DecontX=(-?[\d.]+)", str(row.note))
    return float(m.group(1)) if m else np.nan
disc = s88[(s88.claimed_gene.isin(genes)) & (s88.our_celltype == "Fibroblast")].set_index("claimed_gene")
rep = s92[(s92.claimed_gene.isin(genes)) & (s92.our_celltype == "Fibroblast")].set_index("claimed_gene")

fig, ax = plt.subplots(figsize=(7.5, 4.0))
x = np.arange(len(genes)); w = 0.26
raw_disc = [disc.loc[g, "raw_lfc"] for g in genes]
dx_disc = [dx_lfc_from_note(disc.loc[g]) for g in genes]
raw_rep = [rep.loc[g, "raw_lfc"] if not np.isnan(rep.loc[g, "raw_lfc"]) else 0 for g in genes]  # FIX(2026-12-10): plot signed lfc -- abs() flipped the negative replication IL11 bar
raw_rep_signed = [rep.loc[g, "raw_lfc"] for g in genes]
ax.bar(x - w, raw_disc, w, label="discovery: raw", color="#c0392b")
ax.bar(x, dx_disc, w, label="discovery: DecontX", color="#e0a458")
ax.bar(x + w, raw_rep, w, label="replication (low ambient): raw", color="#7f8c9a")
for i, g in enumerate(genes):
    ax.text(i, max(raw_disc[i], dx_disc[i], abs(raw_rep_signed[i])) + 0.35,
            f"replication padj={rep.loc[g, 'raw_padj']:.2f}", ha="center", fontsize=8)
ax.axhline(0, color="black", lw=0.8)
ax.set_xticks(x); ax.set_xticklabels(genes)
ax.set_ylabel("log2 fold change (fibroblasts, LS vs H)")
ax.set_title("(a) HS IL6/IL11/IL24 programme\nraw lfc: discovery vs DecontX vs low-ambient replication", fontsize=9.5)
ax.legend(frameon=False, fontsize=8)
ax.spines[["top", "right"]].set_visible(False)

fig.tight_layout()
fig.savefig(OUT + "FigF5_hs_ambient_tracking.png", dpi=200)
plt.close(fig)
print("FigF5 saved")

# ---------------- FigF1: registry / availability map ------------------------
reg = pd.read_csv(T + "TableS84_field_reanalysis_registry.csv")
s85 = pd.read_csv(T + "TableS85_field_reanalysis_gene_verdicts.csv")
claims = s85["source"].astype(str)
n_claims = {}
def claims_for(study):
    # map registry study_id -> TableS85 source fragments
    keys = {
        "S01": ["Liu 2024 BP"], "S02": ["Gao 2021 psoriasis"],
        "S04": ["He 2020 AD"], "S06": ["Hughes 2020"],
        "S07": ["S07 AD 2026"], "S08": ["Kim 2023 HS"],
        "S09": ["Kim 2023 HS - replication"], "S10": ["Kim 2023 HS - replication"],
        "S12": ["Kersh 2024"], "S13": ["Zheng 2022 SCLE"]}
    return int(sum(claims.str.contains(k, regex=False).sum() for k in keys.get(study, [])))
reg["n_claims"] = reg.study_id.map(claims_for)
regime_color = {
    "S01": "#e8b4b8", "S02": "#e8b4b8",              # filtered/reduced counts
    "S03": "#b8cfe8", "S04": "#d9a7c7",              # per-sample counts (gateable) / transformed
    "S05": "#cfd8dc", "S06": "#7fb069", "S07": "#7fb069",
    "S08": "#7fb069", "S09": "#7fb069", "S10": "#7fb069",
    "S11": "#7fb069", "S12": "#7fb069", "S13": "#7fb069",
    "S14": "#bdbdbd", "X01": "#e0e0e0", "X02": "#e0e0e0"}
regime_label = {
    "true raw counts (gated)": "#7fb069", "filtered/reduced counts (reduced-mode gate)": "#e8b4b8",
    "per-sample counts": "#b8cfe8", "transformed matrices (proxy only)": "#d9a7c7",
    "FACS-sorted (rescope)": "#cfd8dc", "TBD / excluded": "#e0e0e0"}
regime_of = {"S01": "filtered/reduced counts (reduced-mode gate)", "S02": "filtered/reduced counts (reduced-mode gate)",
             "S03": "per-sample counts", "S04": "transformed matrices (proxy only)",
             "S05": "FACS-sorted (rescope)", "S14": "TBD / excluded", "X01": "TBD / excluded", "X02": "TBD / excluded"}
reg["regime"] = reg.study_id.map(lambda s: regime_of.get(s, "true raw counts (gated)"))

fig, ax = plt.subplots(figsize=(9.5, 4.6))
xs = np.arange(len(reg))
bars = ax.bar(xs, reg.n_claims, color=[regime_color[s] for s in reg.study_id],
              edgecolor="white", linewidth=0.6)
for i, (sid, nc) in enumerate(zip(reg.study_id, reg.n_claims)):
    label = sid if nc else sid
    ax.text(i, nc + 0.35, label, ha="center", fontsize=8, rotation=0)
ax.set_xticks(xs)
ax.set_xticklabels([f"{r.first_author if isinstance(r.first_author, str) and r.first_author else r.study_id}\n{r.year}" for r in reg.itertuples()],
                   fontsize=7, rotation=35, ha="right")
ax.set_ylabel("published claims scored (TableS85)")
ax.set_title("Inflammatory-skin scRNA-seq registry: data-availability regime determines gateability\n"
             "16 candidates -> 9 gated cohort arms, 6 diseases, 58 scored claims (green = true raw counts)", fontsize=9.5)
from matplotlib.patches import Patch
ax.legend(handles=[Patch(facecolor=c, label=l) for l, c in regime_label.items()],
          frameon=False, fontsize=7, loc="upper left")
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(OUT + "FigF1_registry_map.png", dpi=200)
plt.close(fig)
print("FigF1 saved")

# ---------------- FigF6: availability audit matrix --------------------------
fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.8),
                         gridspec_kw={"width_ratios": [1.15, 1]})
# (a) metadata-vs-reality contradictions
ax = axes[0]
contr = [
    ("GSE210939 (SCLE)\nmetadata: 'raw data not included'", "per-sample raw integer count matrices present", "gate ran"),
    ("GSE147424 (He 2020 AD)\nlooks count-like", "gene-wise transformed, non-integer (cell sums 462-4,162)", "gate impossible"),
    ("GSE150672 (Hughes 2020)\nRAW.tar = PBMC files", "skin counts live in differently named supplement", "gate ran (skin CSV)"),
]
ys = np.arange(len(contr))[::-1]
for y, (meta, reality, verdict) in zip(ys, contr):
    ax.text(0.02, y + 0.30, meta, fontsize=7.5, va="top")
    ax.text(0.02, y + 0.02, "reality: " + reality, fontsize=7.5, va="top", color="#444444")
    ax.text(0.02, y - 0.13, "-> " + verdict, fontsize=7.5, va="top",
            color="#c0392b" if "impossible" in verdict else "#1e7d43", fontweight="bold")
ax.set_xlim(0, 1); ax.set_ylim(-0.4, len(contr) - 0.1)
ax.axis("off")
ax.set_title("(a) Three deposits contradicted their own metadata", fontsize=9.5)
# (b) format x gate applicability
ax = axes[1]
reg16 = reg.copy()
cat = {
    "S01": ("filtered", "reduced-mode"), "S02": ("filtered", "reduced-mode"),
    "S03": ("raw", "full"), "S04": ("transformed", "proxy only"), "S05": ("FACS-sorted", "rescope"),
    "S06": ("raw", "full"), "S07": ("raw", "full"), "S08": ("raw", "full"),
    "S09": ("raw", "full"), "S10": ("raw", "full"), "S11": ("raw", "not gated (queued)"),
    "S12": ("raw", "full"), "S13": ("raw", "full"), "S14": ("TBD", "queued"),
    "X01": ("spatial", "excluded"), "X02": ("raw (non-skin)", "excluded")}
fill = {"full": "#7fb069", "reduced-mode": "#e8b4b8", "proxy only": "#d9a7c7",
        "rescope": "#cfd8dc", "not gated (queued)": "#bdbdbd", "queued": "#bdbdbd", "excluded": "#e0e0e0"}
ids = list(cat.keys())
mat = np.array([[fill[cat[s][1]]] for s in ids], dtype=object)
for yi, s in enumerate(ids[::-1]):
    ax.add_patch(plt.Rectangle((0, yi), 0.62, 0.92, facecolor=fill[cat[s][1]], edgecolor="white"))
    ax.text(0.31, yi + 0.46, cat[s][1], ha="center", va="center", fontsize=6.8,
            color="white" if cat[s][1] in ("full", "proxy only") else "#333333")
    ax.text(0.66, yi + 0.46, f"{s} {cat[s][0]}", ha="left", va="center", fontsize=6.8)
ax.set_xlim(0, 1.05); ax.set_ylim(-0.1, len(ids))
ax.axis("off")
ax.set_title("(b) Deposit format determines what the gate can do", fontsize=9.5)
fig.tight_layout()
fig.savefig(OUT + "FigF6_availability_matrix.png", dpi=200)
plt.close(fig)
print("FigF6 saved")
