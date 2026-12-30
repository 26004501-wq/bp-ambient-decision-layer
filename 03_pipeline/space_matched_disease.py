#!/usr/bin/env python3
"""Matched-disease spatial validation: GSE206391 (psoriasis/AD/lichen planus Visium).

Disease labels come from the GEO SOFT sample titles (project IDs do NOT encode
disease: P16357 mixes AD and LP patients). The title's bracket code
(e.g. P16357_1005) is the capture-area id used by the H5 obs. The analysis
repeats the spot-level ambient proxies of TableS115 on the matched disease set,
stratified by disease and lesional status. Proxy layer only: no claim verdict
attaches to it, spots are mixtures, and the original study's preprocessing is
not re-implemented here.
Output: TableS116_space_matched_disease.csv
"""
from __future__ import annotations

import csv
import gzip
import re
from collections import defaultdict
from pathlib import Path

import tempfile
import h5py
import numpy as np
from scipy.sparse import csr_matrix

ROOT = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project")
RES = ROOT / "02_public_data/novelty_resources"
TAB = ROOT / "05_report/tables"
SOFT = Path(tempfile.gettempdir()) / "gse206391.soft.gz"

KER = ["KRT1", "KRT5", "KRT10", "KRT14", "KRT6A", "KRT16"]
FIB = ["COL1A1", "COL1A2", "DPT", "LUM"]
IMM = ["PTPRC", "CD3D", "CD3E", "CD68", "MS4A1"]
END = ["PECAM1", "VWF", "CDH5"]
MYE = ["S100A8", "S100A9", "LYZ", "FCN1", "VCAN", "CD68", "PTPRC", "CD14"]


def soft_capture_disease() -> dict:
    """capture_area -> disease from the SOFT sample titles."""
    out = {}
    pat = re.compile(r"Patient \d+ (non )?lesional ([a-z ]+?), rep \d+ \[(P\d{5}_\d+)\]")
    with gzip.open(SOFT, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_title"):
                m = pat.search(line)
                if m:
                    les, dis, cap = m.groups()
                    dis = dis.strip().lower()
                    dis = {"atopic dermatitis": "AD", "psoriasis": "psoriasis",
                           "lichen planus": "LP"}.get(dis, dis)
                    out[cap] = dis
    return out


def codes_to_labels(f, col):
    cats = [x.decode() if isinstance(x, bytes) else str(x)
            for x in f[f"obs/__categories/{col}"][:]]
    return np.array([cats[i] for i in f[f"obs/{col}"][:]])


def main():
    disease_of_cap = soft_capture_disease()
    print(f"SOFT capture-area->disease map: {len(disease_of_cap)} areas; "
          f"{ {d: list(disease_of_cap.values()).count(d) for d in set(disease_of_cap.values())} }")

    f = h5py.File(RES / "GSE206391_Unfiltered_data.h5", "r")
    gene_names = [x.decode() if isinstance(x, bytes) else str(x)
                  for x in f["var/gene_name"][:]]
    gi = {g: i for i, g in enumerate(gene_names)}
    mat = csr_matrix((f["layers/matrix/data"][:],
                      f["layers/matrix/indices"][:],
                      f["layers/matrix/indptr"][:]),
                     shape=(62968, 20613))
    in_tissue = f["obs/in_tissue"][:]
    # The SOFT title code (e.g. P15509_1001) matches obs `sample` exactly;
    # library_id adds a suffix and capture_area uses instrument codes.
    cap = codes_to_labels(f, "sample")
    biopsy = codes_to_labels(f, "biopsy_type")
    patient = codes_to_labels(f, "patient")
    print("spots:", mat.shape[0], "in_tissue:", int(in_tissue.sum()))

    dis = np.array([disease_of_cap.get(c, "unmapped") for c in cap])
    mapped = dis != "unmapped"
    print("capture areas matched to SOFT titles:",
          len({c for c, d in zip(cap, dis) if d != 'unmapped'}),
          "| unmapped spots:", int((~mapped).sum()))

    keep = (in_tissue == 1) & mapped
    mat = mat[keep, :]
    dis_k = dis[keep]
    bio_k = biopsy[keep]
    pat_k = patient[keep]
    print("analysis spots:", mat.shape[0])

    def panel(genes):
        idx = [gi[g] for g in genes if g in gi]
        missing = [g for g in genes if g not in gi]
        if missing:
            print("  missing genes:", missing)
        return np.asarray(mat[:, idx].sum(axis=1)).ravel()

    K, F = panel(KER), panel(FIB)
    I, E = panel(IMM), panel(END)
    MY = panel(MYE)
    dom = np.where((K >= np.maximum(np.maximum(F, I), E)), "keratinocyte",
          np.where(F >= np.maximum(I, E), "fibroblast",
          np.where(I >= E, "immune", "endothelial")))
    ker_leaky = (K > 0) & (dom != "keratinocyte")
    mye_spill = (MY > 0) & (dom != "immune")

    def summarise(mask, label):
        n = int(mask.sum())
        if n == 0:
            return None
        # NB: denominator must be the stratum, not all spots --
        # (lk & mask).mean() divides by the full array length.
        lk = ker_leaky[mask]
        sp = mye_spill[mask]
        return {
            "stratum": label, "n_spots": n,
            "keratin_dominant_pct": round(100 * float((dom[mask] == "keratinocyte").mean()), 1),
            "fibroblast_dominant_pct": round(100 * float((dom[mask] == "fibroblast").mean()), 1),
            "immune_dominant_pct": round(100 * float((dom[mask] == "immune").mean()), 1),
            "endothelial_dominant_pct": round(100 * float((dom[mask] == "endothelial").mean()), 1),
            "keratin_positive_pct": round(100 * float((K[mask] > 0).mean()), 1),
            "keratin_leaky_nonker_pct": round(100 * float(lk.mean()), 1),
            "median_keratin_umi_leaky": (float(np.median(K[mask][lk])) if lk.any() else None),
            "myeloid_positive_pct": round(100 * float((MY[mask] > 0).mean()), 1),
            "myeloid_in_nonimmune_pct": round(100 * float(sp.mean()), 1),
            "n_patients": len(set(pat_k[mask])),
        }

    rows = []
    for d in ["psoriasis", "AD", "LP"]:
        r = summarise(dis_k == d, f"{d}|ALL")
        if r:
            rows.append(r)
        for b in ["LESIONAL", "NON LESIONAL"]:
            r = summarise((dis_k == d) & (bio_k == b), f"{d}|{b}")
            if r:
                rows.append(r)
    rows.append(summarise(np.ones_like(dis_k, dtype=bool), "ALL"))

    cols = ["stratum", "n_spots", "n_patients", "keratin_dominant_pct",
            "fibroblast_dominant_pct", "immune_dominant_pct",
            "endothelial_dominant_pct", "keratin_positive_pct",
            "keratin_leaky_nonker_pct", "median_keratin_umi_leaky",
            "myeloid_positive_pct", "myeloid_in_nonimmune_pct"]
    with open(TAB / "TableS116_space_matched_disease.csv", "w", newline="",
              encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in cols})

    for r in rows:
        print(f"{r['stratum']:<22} n={r['n_spots']:>6} ker-dom={r['keratin_dominant_pct']:>5} "
              f"leaky={r['keratin_leaky_nonker_pct']:>5} mye-spill={r['myeloid_in_nonimmune_pct']:>5}")
    print("wrote TableS116_space_matched_disease.csv")


if __name__ == "__main__":
    main()
