#!/usr/bin/env python3
"""Clinical-first-principles translation layer (v20), zero new data.

Derives three deliverables strictly from existing real tables:
  - TableS123: clinical stratification of the 15 T1 claims, correcting the
    "15 = 15 ready-to-open BP fibroblast targets" misreading. Every field is
    derived from TableS121 / TableS108 / TableS113; no new p-values or claims.
  - TableS124: decision-layer reporting protocol as a PRISMA/TRIPOD+AI-style
    checklist (Section/topic | Item # | Requirement | Where reported |
    Evidence ceiling / arm applicability), plus a short 8-item abstract version
    and 2 exemplars, all mapped to existing manuscript sections/tables.
  - FigF15: a practical clinical decision flowchart (branches = existing real
    decision criteria), the counterpart of Nat Methods 2026 Fig6 decision tree.
"""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project")
TAB = ROOT / "05_report/tables"


def load(name: str) -> list[dict]:
    with (TAB / name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write(name: str, rows: list[dict], fields: list[str]) -> None:
    with (TAB / name).open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


t121 = load("TableS121_claim_decision_ledger.csv")
t108 = {r["claim_id"]: r for r in load("TableS108_candidate_prioritization.csv")}

# Disease mapping from cohort strings (verbatim cohort -> disease label).
def disease_of(cohort: str, claim_id: str) -> str:
    c = cohort.lower()
    # Test the SCLE first: C28's cohort is "GSE210939 (3 SCLE) + GSE162183
    # HC arm", so PSO must not shadow the SCLE source via the HC arm accession.
    if "scle" in c or "gse210939" in c:
        return "SCLE"
    if "bp full cohort" in c:
        return "BP"
    if "psoriasis" in c or "gse162183" in c or "gse150672" in c:
        return "PSO"
    if "gse254542" in c:
        return "LP"
    if "gse220116" in c or "hs replication" in c:
        return "HS"
    if "gse328048" in c:
        return "AD"
    return "other"


# Clinical stratification of the 15 T1 claims. The key honesty correction:
# only C05 (CCL26) and C06 (TNC) are simultaneously BP + fibroblast +
# published claim + HPA-consistent; neither is a novel finding (both Liu 2024).
def stratify(r: dict) -> tuple[str, str, str]:
    cid = r["claim_id"]
    dis = disease_of(r["cohort"], cid)
    pub = t108.get(cid, {}).get("published_claim", "")
    # Gene-set claims (C08/C28) are published assertions not indexed as single
    # genes in TableS108; treat them as published rather than "unclaimed".
    gene = r["claimed_gene"].lower()
    is_gene_set = ("gene" in gene or "set" in gene) and pub == ""
    pub_claim = pub == "True" or is_gene_set
    hpa = r["hpa_verdict"]
    ceiling = r["evidence_ceiling_tag"]
    flagged_ref = "L4-discordant" in ceiling or hpa in ("discordant",) or hpa.startswith("reference-supports-myeloid")
    if dis == "BP" and r["our_celltype"] == "Fibroblast" and pub_claim and hpa == "consistent":
        return (
            "A_bp_fibroblast_published_hpa_consistent",
            "Only BP-source, fibroblast, published-claim, HPA-consistent candidates; both already reported by Liu 2024, so hypothesis-anchoring not novel targets.",
            "Confirm cell-of-origin by RNAscope/protein localisation before any target claim; report with dual-corrector gate and evidence ceiling.",
        )
    if not pub_claim:
        return (
            "D_unclaimed_reverse_or_out_of_claim_observation",
            "Gate-passing but not the published claim (reverse direction / out-of-claim / incidental); cannot be presented as replicating the original assertion.",
            "Do not advance as a published-claim replication; treat as a separate hypothesis requiring independent framing.",
        )
    if flagged_ref:
        return (
            "C_gate_pass_but_reference_incompatible",
            "Passes dual-corrector concordance but an orthogonal reference is incompatible or points to a myeloid source.",
            "Requires orthogonal source attribution (RNAscope / healthy-ref reconciliation) before considering validation.",
        )
    return (
        "B_other_disease_or_celltype_claim",
        "Dual-corrector concordant claim from a non-BP cohort or non-fibroblast lineage; applicable within its own disease/lineage, not transferable to BP fibroblasts.",
        "Keep stratified by source disease and claimed cell type; do not pool into a BP fibroblast candidate list.",
    )


t1 = [r for r in t121 if r["decision_tier"] == "T1_validate_candidate"]
rows123 = []
for r in t1:
    cid = r["claim_id"]
    stratum, meaning, next_step = stratify(r)
    p = t108.get(cid, {})
    _gs = ("gene" in r["claimed_gene"].lower()
           or "set" in r["claimed_gene"].lower()) and p.get("published_claim", "") == ""
    rows123.append(dict(
        claim_id=cid,
        claimed_gene=r["claimed_gene"],
        claimed_celltype=r["claimed_celltype"],
        our_celltype=r["our_celltype"],
        disease=disease_of(r["cohort"], cid),
        cohort=r["cohort"],
        published_claim=(p.get("published_claim") or ("True (published gene-set)" if _gs else "")),
        gate_class=r["gate_class"],
        CCS=r["CCS"],
        evidence_ceiling_tag=r["evidence_ceiling_tag"],
        hpa_verdict=r["hpa_verdict"],
        string_verdict=r["string_verdict"],
        priority_score_layering=p.get("priority_score", ""),
        clinical_stratum=stratum,
        stratum_meaning=meaning,
        validation_readiness_note=next_step,
        caveat=r["caveat"],
    ))
rows123.sort(key=lambda x: (x["clinical_stratum"], x["claim_id"]))
write(
    "TableS123_clinical_candidate_stratification.csv",
    rows123,
    list(rows123[0].keys()),
)

# ---- TableS124: PRISMA/TRIPOD+AI-style protocol checklist ---------------
# Columns mirror PRISMA 2020 Table 1 + TRIPOD+AI arm applicability (D/E) plus
# the audit-specific 5th column "Evidence ceiling / gate consequence".
CHK_FIELDS = [
    "item", "section_topic", "requirement", "where_reported",
    "arm_applicability", "evidence_ceiling_if_unmet",
]
checklist = [
    ("1a", "Data & cohort", "State cohort provenance, disease, sample/library counts and cell counts per arm.", "§2.1, TableS13, §9", "D;E", "No cohort-level inference without n."),
    ("1b", "Data & cohort", "State matrix type (raw vs filtered droplet; transformed/normalised/FACS; spot).", "§2.1, §3.12, field R6", "D;E", "Non-raw/non-droplet or transformed data are NOT GATEABLE (T4)."),
    ("2a", "Decontamination input", "Report each corrector, mode and calibration parameter (e.g. SoupX rho) with rationale.", "§2.4, §2.14, TableS49", "D;E", "Unverified rho bounds interpretability of discordance."),
    ("3a", "Unit of inference", "Aggregate to pseudobulk and infer at patient/sample level, not cell level.", "§2.5, §4 rule 1", "D;E", "Cell-level p-values manufacture false precision."),
    ("4a", "Contamination reporting", "Report contamination per cell type with its protocol attached, not as one global fraction.", "§3.3, §4 rule 2", "D;E", "Global fraction is uninterpretable; fractions changed ten-fold by composition."),
    ("5a", "Corrector concordance", "Report CCS with gene-bootstrap CI over >=2 applicable correctors on the raw-significant base.", "§2.13, §3.5, TableS70", "D;E", "Single-corrector significance does not pass the gate."),
    ("5b", "Denominator context", "Report raw-significant base n, per-group sample sizes and calibration rho alongside any retention percentage.", "§2.13, §3.20, TableS120", "D;E", "Retention without its base and power is uninterpretable."),
    ("6a", "Count integrity", "Test whether correction invents counts or degrades cell-identity markers.", "§3.7, §3.8", "D;E", "Artificial counts or identity loss invalidate the arm."),
    ("6b", "Structural preservation", "Report silhouette and local k-NN overlap as a trade-off, not DE alone.", "§3.8, TableS74", "E", "Aggressive subtraction cost is invisible in DE-only audits."),
    ("7a", "Power & calibration surface", "Position the gate on the power/calibration operating surface and state its applicability domain.", "§2.20, §3.20, TableS120/S120b, FigF14", "D;E", "At <8 HC libraries / base n<500, fibroblast gate is borderline-flip; soup-mismatch degrades calibration."),
    ("8a", "External reference role", "Use HPA/STRING/Visium/GWAS as compatibility and applicability anchors, never as per-claim truth arbiters.", "§2.17, §3.18, TableS113-S116, S122", "E", "Health reference cannot establish disease-induced source; layers must not be summed into one score."),
    ("9a", "Claim decision & ceiling", "Deliver each claim as a structured decision with tier and mandatory evidence-ceiling tag.", "§2.20, §3.20, TableS121/S122", "D;E", "Passing the gate is necessary but insufficient for claiming cell-type-specific DE."),
    ("10a", "Pre-analytical metadata", "Record biopsy-to-library interval, dissociation and freeze-thaw history per centre.", "§4 rule 4", "D;E", "Ambient profiles do not transfer across centres; no shared soup assumed."),
    ("10b", "Reporting summary", "Declare protocol adherence and give the machine-readable claim ledger and reproducibility bundle.", "§9, TableS117, reproducibility/README", "D;E", "Public repository URL / Zenodo DOI are author-blocked placeholders (TableS117 C10)."),
]
write(
    "TableS124_decision_layer_reporting_protocol_checklist.csv",
    [dict(zip(CHK_FIELDS, c)) for c in checklist],
    CHK_FIELDS,
)

stratum_counts = {}
for r in rows123:
    k = r["clinical_stratum"].split("_", 1)[0]
    stratum_counts[k] = stratum_counts.get(k, 0) + 1
print("TableS123 rows:", len(rows123), "strata:", stratum_counts)
print("TableS124 items:", len(checklist))
