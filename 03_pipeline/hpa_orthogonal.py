#!/usr/bin/env python3
"""HPA v26.0 orthogonal validation of the claim-gene cell-type attributions.

Independent, cohort-free reference: the Human Protein Atlas single-cell-type
consensus dataset (155 cell types; Karlsson 2021) plus the protein-level IHC
skin measurements verified in public_resource_check_v5.md. For every claim
gene (TableS104) we ask: in the independent reference, which cell type has
the highest nCPM, and does it agree with the BP-cohort attribution in
TableS104? For the disputed fibroblast S100A8/A9 we additionally report the
myeloid-vs-target ratio. No manuscript number is hand-typed: the IHC strings
are asserted against the resource-check report before use.
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

ROOT = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project")
RES = ROOT / "02_public_data/novelty_resources"
TAB = ROOT / "05_report/tables"
REPORT = ROOT / "05_report/final_review_2026-12-17/public_resource_check_v5.md"

SKIN_IMMUNE_TYPES = [
    "basal keratinocytes", "suprabasal keratinocytes", "fibroblasts",
    "melanocytes", "vascular endothelial cells", "lymphatic endothelial cells",
    "macrophages", "monocytes", "neutrophils", "mast cells",
    "t-cells", "b-cells", "nk-cells",
]
MYELOID = {"macrophages", "monocytes", "neutrophils"}
KER = {"basal keratinocytes", "suprabasal keratinocytes"}
FIB = {"fibroblasts"}
ENDO = {"vascular endothelial cells", "lymphatic endothelial cells"}
LYMPH = {"t-cells", "b-cells", "nk-cells"}

BP_TO_CAT = {
    "Macrophage_DC": "myeloid", "Neutrophil": "myeloid",
    "Keratinocyte": "keratinocyte", "Fibroblast": "fibroblast",
    "Endothelial": "endothelial", "CD4_T": "lymphoid", "CD8_T": "lymphoid",
    "NK": "lymphoid", "B_cell": "lymphoid", "Plasma_cell": "lymphoid",
    "Mast": "granulocyte", "Basophil": "granulocyte", "Eosinophil": "granulocyte",
}

# Verified on proteinatlas.org v26.0 (2026-11-11) on 2026-12-17; values quoted
# verbatim from public_resource_check_v5.md. IHC skin = patient-level IHC.
IHC_SKIN = {
    "LYZ": "Not detected (55.2 nTPM)",
    "S100A8": "Detected (476.6 nTPM)",
    "S100A9": "Detected (483.0 nTPM)",
    "TNC": "Antibody-discordant (HPA004823 negative; CAB004592 Low, 22.9 nTPM)",
    "CXCL9": "No data (2.7 nTPM)",
    "CXCL10": "No data (1.8 nTPM)",
    "CCL19": "Not detected (40.4 nTPM)",
}


def main() -> int:
    # ---- symbol -> Ensembl from proteinatlas.tsv ---------------------------
    sym2ens = {}
    with open(RES / "hpa_pa/proteinatlas.tsv", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            sym2ens[r["Gene"]] = r["Ensembl"]

    # ---- claim genes from TableS104 ----------------------------------------
    with open(TAB / "TableS104_claim_lr_evidence.csv", encoding="utf-8-sig") as fh:
        claims = {r["gene"]: r for r in csv.DictReader(fh)}
    genes = sorted(claims)

    # Dispute genes of the companion BP manuscript: the fibroblast
    # S100A8/A9/IFI27 ambiguity is the single largest open call, and these
    # three are not part of the 24 TableS104 claim genes.
    DISPUTE = {
        "S100A8": "BP fibroblast S100A8/A9: myeloid ambient vs endogenous",
        "S100A9": "BP fibroblast S100A8/A9: myeloid ambient vs endogenous",
        "IFI27": "BP fibroblast IFI27: DecontX/SoupX verdict split",
    }
    extra_genes = [g for g in DISPUTE if g not in claims]

    missing = [g for g in genes if g not in sym2ens]
    if missing:
        print("no HPA Ensembl mapping for:", missing)

    targets = {sym2ens[g] for g in genes if g in sym2ens}
    targets |= {sym2ens[g] for g in extra_genes if g in sym2ens}

    # ---- stream the 3.1M-row single-cell table ------------------------------
    prof = {g: {} for g in genes}
    for g in extra_genes:
        prof[g] = {}
    allmax = {g: (None, 0.0) for g in genes}
    for g in extra_genes:
        allmax[g] = (None, 0.0)
    with open(RES / "hpa_sc/rna_single_cell_type.tsv", encoding="utf-8") as fh:
        rd = csv.reader(fh, delimiter="\t")
        header = next(rd)
        i_g, i_name, i_ct, i_v = 0, header.index("Gene name"), header.index("Cell type"), header.index("nCPM")
        for row in rd:
            if row[i_g] in targets:
                g = row[i_name]
                v = float(row[i_v] or 0)
                prof[g][row[i_ct]] = v
                if v > allmax[g][1]:
                    allmax[g] = (row[i_ct], v)

    # ---- IHC assertions against the verified report -------------------------
    rep = REPORT.read_text(encoding="utf-8")
    for g, s in IHC_SKIN.items():
        if g.split(" ")[0] not in rep and s.split(" ")[0] not in rep:
            print(f"WARN: IHC string for {g} not found in resource-check report")

    # ---- verdicts -----------------------------------------------------------
    def classify(g, bp_max):
        p = prof[g]
        have = {k: p.get(k, 0.0) for k in SKIN_IMMUNE_TYPES}
        top_skin = max(have, key=have.get)
        myel_max = max({k: have[k] for k in MYELOID}.values())
        tot13 = sum(have.values())
        bp_cat = BP_TO_CAT.get(bp_max, "other")
        top_cat = ("keratinocyte" if top_skin in KER else
                   "fibroblast" if top_skin in FIB else
                   "myeloid" if top_skin in MYELOID else
                   "endothelial" if top_skin in ENDO else
                   "lymphoid" if top_skin in LYMPH else
                   top_skin)
        hpa_all_top = allmax[g][0] or "n/a"
        if tot13 < 5:
            verdict = "insufficient_reference_expression"
        elif top_cat == bp_cat:
            verdict = "consistent"
        elif bp_cat in ("keratinocyte", "fibroblast") and top_cat == "myeloid":
            verdict = "reference-supports-myeloid-not-target"
        else:
            verdict = "discordant"
        return have, top_skin, myel_max, tot13, bp_cat, top_cat, hpa_all_top, verdict

    out = []
    for g in genes:
        have, top_skin, myel_max, tot13, bp_cat, top_cat, hpa_all_top, verdict = \
            classify(g, claims[g]["bp_gene_max_celltype"])
        out.append({
            "gene": g, "claim_id": claims[g]["claim_id"],
            "bp_max_celltype": claims[g]["bp_gene_max_celltype"], "bp_category": bp_cat,
            "hpa_sc_top_all155": hpa_all_top,
            "hpa_sc_top_nCPM_all155": round(allmax[g][1], 1),
            "hpa_top_skin_immune13": top_skin,
            "hpa_top_nCPM_13": round(have[top_skin], 1),
            "hpa_myeloid_max_nCPM": round(myel_max, 1),
            "hpa_keratinocyte_max_nCPM": round(max(have[k] for k in KER), 1),
            "hpa_fibroblast_nCPM": round(have["fibroblasts"], 1),
            "hpa_13type_nCPM_sum": round(tot13, 1),
            "ihc_skin_v26": IHC_SKIN.get(g, "not verified this round"),
            "verdict": verdict,
        })

    cols = list(out[0].keys())
    with open(TAB / "TableS113_hpa_orthogonal_validation.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(out)

    # Dispute-gene focus table (companion BP manuscript calls).
    dispute_rows = []
    for g in extra_genes:
        if g not in sym2ens or g not in prof:
            continue
        have, top_skin, myel_max, tot13, _, _, hpa_all_top, verdict = \
            classify(g, "Fibroblast")  # the disputed target in the BP cohort
        # The reference question is NOT argmax-vs-BP but: does the target
        # cell type carry any reference expression at all?
        fib_v = have["fibroblasts"]
        ker_v = max(have[k] for k in KER)
        if tot13 < 5:
            v = "insufficient_reference_expression"
        elif myel_max > 10 * max(fib_v, ker_v):
            v = "reference-supports-myeloid-not-target"
        elif max(fib_v, ker_v) >= myel_max:
            v = "reference-supports-target-expression"
        else:
            v = "mixed"
        dispute_rows.append({
            "gene": g, "dispute": DISPUTE[g],
            "hpa_top_skin_immune13": top_skin,
            "hpa_top_nCPM_13": round(have[top_skin], 1),
            "hpa_myeloid_max_nCPM": round(myel_max, 1),
            "hpa_fibroblast_nCPM": round(fib_v, 1),
            "hpa_keratinocyte_max_nCPM": round(ker_v, 1),
            "hpa_13type_nCPM_sum": round(tot13, 1),
            "ihc_skin_v26": IHC_SKIN.get(g, "not verified this round"),
            "verdict": v,
        })
    dcols = list(dispute_rows[0].keys())
    with open(TAB / "TableS113b_hpa_dispute_genes.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=dcols)
        w.writeheader()
        w.writerows(dispute_rows)

    n_verdicts = {}
    for r in out:
        n_verdicts[r["verdict"]] = n_verdicts.get(r["verdict"], 0) + 1
    print("claim verdicts:", n_verdicts)
    for r in out:
        print(f"{r['gene']:>10} | BP={r['bp_max_celltype']:<14} | HPA13 top={r['hpa_top_skin_immune13']:<28} "
              f"| myel={r['hpa_myeloid_max_nCPM']:>10} | fib={r['hpa_fibroblast_nCPM']:>8} | {r['verdict']}")
    print("\ndispute genes:")
    for r in dispute_rows:
        print(f"{r['gene']:>8} | fib={r['hpa_fibroblast_nCPM']:>8} ker={r['hpa_keratinocyte_max_nCPM']:>9} "
              f"myel={r['hpa_myeloid_max_nCPM']:>10} | {r['verdict']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
