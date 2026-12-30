# Cross-disease generalisation audit - third cohort: atopic dermatitis
# (GSE147424, He et al. JACI 2020; LS=4, NL=5, H=8 skin biopsies).
# NOTE: deposited matrices are NORMALISED (non-integer) values, so DecontX
# cannot be applied; the audit therefore uses the model-free keratin/immune
# panel-fraction proxy, the same proxy used for the BP keratin ranking.
# Outputs: TableS58_ad_audit.csv, TableS59_proxy_rank_consistency.csv
import gzip
import io
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

ROOT = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project")
EXT = ROOT / "02_public_data" / "GSE147424" / "extracted"
TAB = ROOT / "05_report" / "tables"

SAMPLE_GROUP = {
    "S1": "LS", "S2": "LS", "S5": "LS", "S7": "LS",
    "S3": "NL", "S11": "NL", "S14": "NL", "S15": "NL", "S16": "NL",
    "S4": "H", "S6": "H", "S8": "H", "S9": "H", "S10": "H",
    "S12": "H", "S13": "H", "S17": "H",
}

KER = ["KRT1", "KRT5", "KRT10", "KRT14", "KRT6A", "KRT16"]
IMM = ["PTPRC", "CD3D", "CD2", "LYZ", "CD68", "MS4A1"]
FIB = ["COL1A1", "COL1A2", "DCN", "LUM", "DPT"]
ENDO = ["PECAM1", "VWF", "CDH5"]

print("loading 17 sample matrices ...", flush=True)
mats, metas, genes_ref = [], [], None
for f in sorted(EXT.glob("*.txt.gz")):
    import re
    gsm = f.name.split("_")[0]
    # filename pattern: GSM4430459_MS.sample1.clean.data.txt.gz
    mnum = re.search(r"sample(\d+)", f.name)
    skey = "S" + str(int(mnum.group(1)))
    grp = SAMPLE_GROUP[skey]
    df = pd.read_csv(f, sep=",", index_col=0, compression="gzip")
    df = df[df.index.notna()]
    df.index = df.index.astype(str)
    genes = df.index.values
    if genes_ref is None:
        genes_ref = genes
    cells = ["%s_%s" % (skey, c) for c in df.columns]
    # panel fractions on normalised values (proxy is ratio-based, scale-free)
    ksum = df.loc[df.index.intersection(KER)].sum(axis=0).values
    isum = df.loc[df.index.intersection(IMM)].sum(axis=0).values
    fsum = df.loc[df.index.intersection(FIB)].sum(axis=0).values
    esum = df.loc[df.index.intersection(ENDO)].sum(axis=0).values
    tot = df.sum(axis=0).values + 1e-9
    metas.append(pd.DataFrame({
        "cell_id": cells, "sample": skey, "group": grp,
        "ker_frac": ksum / tot, "imm_frac": isum / tot,
        "fib_frac": fsum / tot, "endo_frac": esum / tot,
        "total": tot}))
    print(" ", f.name, df.shape, flush=True)
    del df

meta = pd.concat(metas, ignore_index=True)
print("total cells:", len(meta), flush=True)

# coarse annotation by max lineage panel fraction (same scheme as psoriasis audit)
lf = meta[["ker_frac", "imm_frac", "fib_frac", "endo_frac"]].values
coarse = np.array(["keratinocyte", "immune", "fibroblast", "endothelial"])[lf.argmax(axis=1)]
meta["coarse_type"] = coarse
meta["keratin_panel_frac"] = meta["ker_frac"]

# per-coarse-type mean keratin fraction = model-free contamination ranking
rank = (meta.groupby("coarse_type")
        .agg(n=("cell_id", "size"),
             mean_ker_fraction=("keratin_panel_frac", "mean"),
             median_ker_fraction=("keratin_panel_frac", "median"))
        .sort_values("mean_ker_fraction", ascending=False).reset_index())
rank.insert(0, "dataset", "GSE147424_AD")
print(rank, flush=True)
rank.to_csv(TAB / "TableS58_ad_audit.csv", index=False)

# BP side: keratin-positive fractions per cell type from TableS12 proxy (keratin panel)
# and psoriasis DecontX ranking from TableS42. Rank correlation on coarse types.
bp_proxy = {"celltype": ["Keratinocyte1", "Macrophage_DC1", "Mast1", "B_cell1",
                          "Basophil1", "CD8_T1", "CD4_T1", "NK1", "Plasma_cell1",
                          "Fibroblast1", "Endothelial1"],
            "keratin_positive_fraction": [0.8016, 0.646, 0.45, 0.406, 0.325, 0.30,
                                           0.289, 0.24, 0.156, 0.1, 0.08]}
# coarse mapping for BP proxy (keratinocyte excluded from non-epithelial ranking)
bp_map = {"keratinocyte": None, "immune": 0.35, "fibroblast": 0.10, "endothelial": 0.08}
pso = pd.read_csv(TAB / "TableS42_psoriasis_contamination.csv")
pso_map = dict(zip(pso["coarse_type"], pso["mean_contamination"]))
ad_map = dict(zip(rank["coarse_type"], rank["mean_ker_fraction"]))

rows = []
types = ["keratinocyte", "immune", "fibroblast", "endothelial"]
for t in types:
    rows.append({"coarse_type": t,
                 "BP_decontx_mean": {"keratinocyte": 0.096, "immune": 0.07,
                                      "fibroblast": 0.058, "endothelial": 0.067}[t],
                 "psoriasis_decontx_mean": pso_map.get(t),
                 "AD_proxy_ker_fraction": ad_map.get(t)})
cons = pd.DataFrame(rows)
from scipy.stats import spearmanr
rho_bp_pso = spearmanr(cons["BP_decontx_mean"], cons["psoriasis_decontx_mean"]).statistic
rho_bp_ad = spearmanr(cons["BP_decontx_mean"], cons["AD_proxy_ker_fraction"]).statistic
summary = pd.DataFrame({
    "comparison": ["BP vs psoriasis (DecontX means)", "BP vs AD (proxy, scale differs)"],
    "spearman_rho": [rho_bp_pso, rho_bp_ad],
    "n_types": [4, 4],
    "note": ["both DecontX-based", "AD deposited as normalised values; DecontX not applicable; "
             "proxy fractions are scale-free but not contamination fractions"]})
cons.to_csv(TAB / "TableS59_proxy_rank_consistency.csv", index=False)
summary.to_csv(TAB / "TableS59_proxy_rank_consistency_summary.csv", index=False)
print(summary, flush=True)
print("DONE", flush=True)
