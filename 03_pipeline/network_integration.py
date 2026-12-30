#!/usr/bin/env python3
"""P3-D: multi-omics evidence integration for the gated claims (TableS108).

Joins, per gene-level claim:
  * gate verdict + CCS                      (TableS85)
  * ligand/receptor annotation + partners   (TableS104, OmniPath intercell)
  * BP-cohort expression maximum cell type  (TableS104)
  * PPI degree + myeloid-neighbour fraction (TableS105 / TableS106)
  * TF / pathway membership                 (DoRothEA / PROGENy resources)
  * bulk keratinocyte direction             (TableS40, GSE280619)
  * FinnGen BP cis-lookup                   (TableS65)
  * S100A8/A9 myeloid probe                 (TableS81)

The composite score is an EXPLICIT, DOCUMENTED HEURISTIC used only to order
candidates for follow-up -- it is not a statistical quantity and no p-value is
attached to it. Weights are printed in the output so a reader can re-derive or
change them.
"""
import csv
from pathlib import Path

ROOT = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project")
TAB = ROOT / "05_report/tables"
NET = ROOT / "02_public_data/network_resources"

def load(p):
    with open(p, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))

s85 = load(TAB / "TableS85_field_reanalysis_gene_verdicts.csv")
lr = {r["claim_id"]: r for r in load(TAB / "TableS104_claim_lr_evidence.csv")}
ppi = {r["gene"]: r for r in load(TAB / "TableS105_claim_ppi_stats.csv")}
mye = {r["gene"]: r for r in load(TAB / "TableS106_myeloid_neighborhood_enrichment.csv")}

def gene_level(x):
    import re
    return bool(re.match(r"^[A-Za-z0-9][A-Za-z0-9-]*$", x)) and not re.search(
        r"set|genes|panel|MHC|ISG|chemokine", x, flags=re.I)

# --- TF / pathway membership from the fetched resources ----------------------
import gzip
def read_rds_symbols(path, col):
    """Read an RDS written by fetch_network_resources.R without R: not possible.
    Instead use the CSV manifest-free fallback: the decoupleR resources are
    re-fetched in R for this table (see 03_pipeline/network_integration.R)."""
    return {}

# activity membership is produced in R (network_integration.R) and merged here
act_path = TAB / "TableS107_claim_network_membership.csv"
act = {r["gene"]: r for r in load(act_path)} if act_path.exists() else {}

# --- bulk + GWAS + probe ---------------------------------------------------
# per-gene bulk layer: BP-IgG-treated keratinocyte bulk RNA-seq (GSE280619).
# TableS40 is a metric/value summary, NOT a per-gene table -- joining it would
# silently produce an empty layer, so the per-gene edgeR table is used instead.
bulk = {}
p8 = TAB / "TableS8_bulk_edgeR_DE.csv"
if p8.exists():
    for r in load(p8):
        g = (r.get("symbol") or "").strip()
        if g:
            bulk[g.upper()] = r
gwas = {}
p65 = TAB / "TableS65_ccs_cis_lookup.csv"
BONF = 0.05 / 46276.0   # v15: Bonferroni across the 46,276 variants tested
if p65.exists():
    for r in load(p65):
        g = r.get("gene") or r.get("Gene") or ""
        if g:
            try:
                p = float(r["regional_min_p"])
            except (KeyError, ValueError):
                p = None
            r["_tier"] = ("bonferroni" if (p is not None and p < BONF) else
                          "suggestive" if r.get("suggestive_1e5") == "True" else "looked_up")
            r["_min_p"] = p
            gwas[g.upper()] = r
probe = {}
p81 = TAB / "TableS81_s100a8_myeloid_regression.csv"
if p81.exists():
    for r in load(p81):
        probe[r["gene"].upper()] = r

def lineclass(r):
    g = r["gate_class"].strip().lower()
    if "not-reproducible" in g: return "not-reproducible"
    if "not gateable" in g or "not-gated" in g: return "ungatable"
    if "borderline" in g: return "borderline"
    if "fail" in g: return "fails"
    if "tool" in g: return "tool-dependent"
    if "robust" in g: return "robust"
    return "erased"

WEIGHTS = {
    "published_robust": 3, "unclaimed_robust": 1, "tool_dependent": 0,
    "erased": -1, "step0": -1, "ungatable": 0, "category": 0,
    "lr_annotated": 1, "ppi_degree_ge_median": 1, "tf_or_pathway_target": 1,
    "bulk_fdr_lt_005": 1, "gwas_bonferroni": 2, "gwas_suggestive": 1,
    "myeloid_probe_sig": 1,
}

deg_vals = [int(v["degree"]) for v in ppi.values() if v["in_ppi"] == "TRUE" and v["degree"]]
# audit v3: len//2 is the UPPER median; use the true median (66.5 here)
if deg_vals:
    _s = sorted(deg_vals); _n = len(_s)
    deg_med = _s[_n//2] if _n % 2 else (_s[_n//2 - 1] + _s[_n//2]) / 2
else:
    deg_med = 0

out = []
for r in s85:
    g = r["claimed_gene"].strip()
    if not gene_level(g):
        continue
    cls = lineclass(r)
    published = not any(t in r["gate_class"].lower() for t in ("inverse", "out-of-claim"))
    L = lr.get(r["claim_id"], {})
    P = ppi.get(g, {})
    M = mye.get(g, {})
    A = act.get(g.upper(), {})
    B = bulk.get(g.upper(), {})
    G = gwas.get(g.upper(), {})
    S = probe.get(g.upper(), {})

    layers, score, notes = [], 0, []
    if cls == "robust":
        if published: score += WEIGHTS["published_robust"]; layers.append("published_robust")
        else: score += WEIGHTS["unclaimed_robust"]; layers.append("unclaimed_robust")
    elif cls == "tool-dependent": layers.append("tool_dependent")
    elif cls == "erased": score += WEIGHTS["erased"]; layers.append("erased")
    elif cls == "not-reproducible": score += WEIGHTS["step0"]; layers.append("step0")
    elif cls == "ungatable": layers.append("ungatable")
    else: layers.append("category")

    if L.get("n_partners") and int(L["n_partners"]) > 0:
        score += WEIGHTS["lr_annotated"]; layers.append("lr_annotated")
    else:
        notes.append("no intercell annotation")
    if P.get("in_ppi") == "TRUE" and P.get("degree") and int(P["degree"]) >= deg_med:
        score += WEIGHTS["ppi_degree_ge_median"]; layers.append("ppi_hub")
    if A.get("tf_targets") or A.get("pathways"):
        score += WEIGHTS["tf_or_pathway_target"]; layers.append("tf_or_pathway_target")
    if B:
        try:
            fdr = float(B.get("FDR", "1"))
        except ValueError:
            fdr = 1.0
        if fdr < 0.05:
            score += WEIGHTS["bulk_fdr_lt_005"]; layers.append("bulk_fdr_lt_005")
        else:
            layers.append("bulk_measured_ns")
    if G:
        if G.get("_tier") == "bonferroni":
            score += WEIGHTS["gwas_bonferroni"]; layers.append("gwas_bonferroni")
        elif G.get("_tier") == "suggestive":
            score += 1; layers.append("gwas_suggestive")
        else:
            layers.append("gwas_looked_up_ns")
    if S and S.get("p_value") and float(S["p_value"]) < 0.05:
        score += WEIGHTS["myeloid_probe_sig"]; layers.append("myeloid_probe_sig")

    out.append({
        "claim_id": r["claim_id"], "gene": g, "source": r["source"],
        "our_celltype": r["our_celltype"], "gate_class": r["gate_class"],
        "verdict_class": cls, "published_claim": published,
        "lr_roles_source": L.get("roles_as_source", ""),
        "lr_n_partners": L.get("n_partners", ""),
        "bp_max_celltype": L.get("bp_gene_max_celltype", ""),
        "bp_partner_max_celltype": L.get("bp_partner_max_celltype", ""),
        "ppi_degree": P.get("degree", ""),
        "myeloid_neighbor_frac": P.get("myeloid_neighbor_frac", ""),
        "myeloid_enrichment_p": M.get("p_empirical", ""),
        "tf_regulons": A.get("tf_targets", ""),
        "pathways": A.get("pathways", ""),
        "bulk_logFC": B.get("logFC", ""), "bulk_FDR": B.get("FDR", ""),
        "finngen_regional_min_p": (G.get("_min_p") if G else ""),
        "finngen_tier": (G.get("_tier") if G else ""),
        "evidence_layers": ";".join(layers),
        "n_layers": len(layers),
        "priority_score": score,
        "notes": "; ".join(notes),
    })

# audit v3 major: the manuscripts claimed the weights are printed in TableS108 --
# they were only in the script. Write them as their own table.
with open(TAB / "TableS108b_priority_weights.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["layer", "weight", "meaning"])
    for k, v in WEIGHTS.items():
        w.writerow([k, v, {
            "published_robust": "gate verdict robust AND the claim was published by the original study",
            "unclaimed_robust": "robust but an observation we made, not a published claim",
            "tool_dependent": "retained by one corrector only",
            "erased": "raw-significant, retained by neither corrector",
            "step0": "did not reach raw significance under our pipeline",
            "ungatable": "transformed matrix / outside the two-lineage scope",
            "category": "category-level (panel) claim",
            "lr_annotated": "has >=1 OmniPath intercellular-communication partner",
            "ppi_degree_ge_median": "interactome degree >= median degree of claim genes",
            "tf_or_pathway_target": "member of a DoRothEA regulon or PROGENy pathway",
            "bulk_fdr_lt_005": "BP-IgG keratinocyte bulk (GSE280619) edgeR FDR < 0.05",
            "gwas_bonferroni": "FinnGen R11 regional min p below 0.05/46276",
            "gwas_suggestive": "FinnGen regional min p flagged suggestive (1e-5)",
            "myeloid_probe_sig": "S100A8/A9 myeloid probe p < 0.05",
        }.get(k, "")])

out.sort(key=lambda x: (-x["priority_score"], x["claim_id"]))
with open(TAB / "TableS108_candidate_prioritization.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)

print(f"TableS108 rows: {len(out)} | median PPI degree: {deg_med}")
print("weights table: TableS108b_priority_weights.csv")
print("weights:", WEIGHTS)
print("\ntop 12 candidates:")
for r in out[:12]:
    print(f"  {r['priority_score']:>3}  {r['claim_id']} {r['gene']:<10} {r['verdict_class']:<18} "
          f"published={r['published_claim']!s:<5} layers={r['evidence_layers']}")
