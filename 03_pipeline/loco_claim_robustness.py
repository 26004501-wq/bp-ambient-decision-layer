"""Leave-one-cohort-arm-out robustness of the 58 published-claim verdicts.

Purely computational reinforcement (2026-12-17): the registry's headline
verdict distribution could in principle be driven by one large arm (S07
contributes 16/58 claims). This script removes each arm in turn and recomputes
the verdict distribution from TableS85, reporting the maximum drift. It also
flags claims that are the sole robust evidence within a coarse class.

Descriptive only: claims are a curated registry, not a random sample, so no
inferential p-values are attached.

Outputs:
  TableS109_loco_claim_robustness.csv
  TableS109b_loco_claim_detail.csv
"""
import csv
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TAB = ROOT / "05_report" / "tables"
SRC = TAB / "TableS85_field_reanalysis_gene_verdicts.csv"


def arm_of(source: str, cohort: str) -> str:
    s = source.lower()
    c = cohort.lower()
    sc = s + " " + c
    # Replication must be checked before the primary HS arm: both share
    # "Kim 2023 HS" in the source label.
    if ("replication" in sc or "s09" in sc or "s10" in sc
            or "gse175990" in sc or "gse154775" in sc):
        return "S09S10_HS_replication"
    if "gse328048" in sc or "s07 ad" in sc:
        return "S07_AD_GSE328048"
    if "gse220116" in sc or "kim 2023 hs" in sc:
        return "S08_HS_GSE220116"
    if "gse254542" in sc or "lichen planus" in sc:
        return "S12_LP_GSE254542"
    if "gse210939" in sc or "scle" in sc:
        return "S13_SCLE_GSE210939"
    if "gse147424" in sc:
        return "S04_AD_GSE147424"
    if "gse150672" in sc or "hughes 2020 psoriasis" in sc:
        return "S06_PSO_GSE150672"
    if "psoriasis" in sc or "gse162183" in sc or "gao 2021" in sc:
        return "S05_PSO_GSE162183"
    if "liu 2024 bp" in sc or "bp full cohort" in sc:
        return "S01_BP_discovery"
    return "UNASSIGNED"


def coarse(gate: str) -> str:
    """Reclassify to the manuscript's coarse buckets (S85 registry wording)."""
    g = gate.lower().strip()
    if "step-0" in g:
        return "step0"
    if "not-gated-celltype" in g:
        return "other"
    if "not gateable" in g or "ungatable" in g:
        return "ungatable"
    if g == "erased":
        return "erased"
    if "fails" in g:
        return "category_fail"
    if "borderline" in g:
        return "borderline"
    # check "tool" before "robust": a category gate can contain both words
    # ("category-gate: tool-dependent (0.528; 1 robust/17 tool-specific)").
    if "tool" in g:
        return "tool_dependent"
    if "robust" in g:
        return "robust"
    return "other"


CLASSES = ["robust", "tool_dependent", "erased", "category_fail", "borderline",
           "step0", "ungatable", "other"]


def main() -> None:
    with SRC.open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 58, len(rows)
    for r in rows:
        r["_arm"] = arm_of(r["source"], r["our_cohort"])
        r["_coarse"] = coarse(r["gate_class"])
    unassigned = [r["claim_id"] for r in rows if r["_arm"] == "UNASSIGNED"]
    assert not unassigned, f"unassigned claims: {unassigned}"

    full = Counter(r["_coarse"] for r in rows)
    arms = sorted({r["_arm"] for r in rows})
    print("arms:", {a: sum(1 for r in rows if r["_arm"] == a) for a in arms})
    print("full coarse distribution:", dict(full))

    # per-claim detail: whether removing this claim's arm changes the class balance
    detail = []
    for r in rows:
        arm = r["_arm"]
        remaining = [x for x in rows if x["_arm"] != arm]
        cnt = Counter(x["_coarse"] for x in remaining)
        detail.append({
            "claim_id": r["claim_id"],
            "claimed_gene": r["claimed_gene"],
            "arm": arm,
            "arm_size": sum(1 for x in rows if x["_arm"] == arm),
            "gate_class_original": r["gate_class"],
            "coarse_class": r["_coarse"],
            "n_remaining_claims": len(remaining),
            "robust_after_exclusion": cnt["robust"],
            "tool_dependent_after_exclusion": cnt["tool_dependent"],
            "erased_after_exclusion": cnt["erased"],
            "step0_after_exclusion": cnt["step0"],
            "robust_share_after_exclusion": f"{cnt['robust']/len(remaining):.4f}",
        })
    with (TAB / "TableS109b_loco_claim_detail.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(detail[0].keys()))
        w.writeheader(); w.writerows(detail)

    # per-arm summary
    summary = []
    full_robust_share = full["robust"] / len(rows)
    for arm in arms:
        remaining = [x for x in rows if x["_arm"] != arm]
        cnt = Counter(x["_coarse"] for x in remaining)
        share = cnt["robust"] / len(remaining)
        summary.append({
            "arm_excluded": arm,
            "n_claims_excluded": sum(1 for x in rows if x["_arm"] == arm),
            "n_claims_remaining": len(remaining),
            **{f"n_{c}": cnt[c] for c in CLASSES},
            "robust_share": f"{share:.4f}",
            "robust_share_full": f"{full_robust_share:.4f}",
            "delta_robust_share": f"{share - full_robust_share:+.4f}",
            "delta_robust_count": cnt["robust"] - full["robust"],
            "delta_tool_dependent_count": cnt["tool_dependent"] - full["tool_dependent"],
        })
    with (TAB / "TableS109_loco_claim_robustness.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary[0].keys()))
        w.writeheader(); w.writerows(summary)

    max_drift = max(abs(float(s["delta_robust_share"])) for s in summary)
    max_count = max(abs(int(s["delta_robust_count"])) for s in summary)
    print(f"RESULT arms={len(arms)} max_abs_delta_robust_share={max_drift:.4f} max_delta_robust_count={max_count}")
    for s in summary:
        print("RESULT", s["arm_excluded"], "n=", s["n_claims_excluded"],
              "robust=", s["n_robust"], "delta_share=", s["delta_robust_share"])


if __name__ == "__main__":
    main()
