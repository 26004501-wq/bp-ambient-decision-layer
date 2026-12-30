import csv, math
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project")
tab = root / "05_report/tables"
fig_dir = root / "05_report/figures"

sc = {}
for r in csv.DictReader(open(root / "04_results/public_pilot/results/pseudobulk_DE.csv", encoding="utf-8-sig")):
    if r["celltype"] == "Keratinocyte1" and r["compartment"] == "skin":
        sc[r["gene"]] = (float(r["log2FoldChange"]), r["padj"])
bulk = {}
for r in csv.DictReader(open(tab / "TableS8_bulk_edgeR_DE.csv", encoding="utf-8-sig")):
    sym = r.get("symbol") or r.get("symbol.x")
    if sym:
        bulk[sym] = (float(r["logFC"]), r["FDR"])
both = [(g, sc[g][0], bulk[g][0]) for g in sc if g in bulk]

def rho(pairs):
    n = len(pairs)
    if n < 3:
        return float("nan")
    mx = sum(p[1] for p in pairs) / n
    my = sum(p[2] for p in pairs) / n
    sx = math.sqrt(sum((p[1] - mx) ** 2 for p in pairs))
    sy = math.sqrt(sum((p[2] - my) ** 2 for p in pairs))
    return sum((p[1] - mx) * (p[2] - my) for p in pairs) / (sx * sy)

all_p = [(g, x, y) for g, x, y in both]
sig_p = [(g, x, y) for g, x, y in both
         if sc[g][1] and float(sc[g][1]) < 0.05 and bulk[g][1] and float(bulk[g][1]) < 0.05]
big_p = [(g, x, y) for g, x, y in both if abs(x) > 1 and abs(y) > 1]

vals = [rho(all_p), rho(sig_p), rho(big_p)]
ns = [len(all_p), len(sig_p), len(big_p)]
labels = ["All genes", "Sig. in both", "|log2FC|>1 in both"]

rows = list(csv.DictReader(open(tab / "TableS11_scRNA_bulk_overlap.csv", encoding="utf-8-sig")))
new_rows = [r for r in rows if not r["metric"].startswith("rho_")]
for lab, v, n in zip(labels, vals, ns):
    new_rows.append({"metric": f"rho_{lab.replace(' ', '_').replace('.', '')}", "value": f"{v:.4f}"})
    new_rows.append({"metric": f"n_{lab.replace(' ', '_').replace('.', '')}", "value": n})
with open(tab / "TableS11_scRNA_bulk_overlap.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=["metric", "value"])
    w.writeheader(); w.writerows(new_rows)

fig, axes = plt.subplots(1, 2, figsize=(10, 4.4))
axes[0].bar(range(3), vals, color=["#8DA0CB", "#E78AC3", "#FC8D62"])
axes[0].set_xticks(range(3)); axes[0].set_xticklabels(labels, rotation=20, ha="right")
axes[0].axhline(0, color="#555", lw=0.8)
axes[0].set_ylabel("Spearman rho"); axes[0].set_title("Direction consistency (scRNA vs bulk)")
axes[0].set_ylim(-0.8, 0.6)
for i, (v, n) in enumerate(zip(vals, ns)):
    axes[0].text(i, v + 0.05 * (-1 if v < 0 else 1), f"rho={v:.2f}\nn={n}", ha="center", fontsize=8)
xs = [p[1] for p in big_p]; ys = [p[2] for p in big_p]
axes[1].scatter(xs, ys, s=8, alpha=0.6, color="#D55E00")
axes[1].axhline(0, color="#555", lw=0.8); axes[1].axvline(0, color="#555", lw=0.8)
axes[1].set_xlabel("log2FC scRNA (BP vs HC skin)"); axes[1].set_ylabel("logFC bulk (BP-IgG vs control)")
axes[1].set_title("|log2FC|>1 in both datasets")
fig.tight_layout()
fig.savefig(fig_dir / "Fig6D2_corr_strata.png", dpi=300, bbox_inches="tight")
fig.savefig(fig_dir / "Fig6D2_corr_strata.pdf", bbox_inches="tight")
print("saved stratified correlation figure")
