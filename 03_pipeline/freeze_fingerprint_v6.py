#!/usr/bin/env python3
"""Freeze the input fingerprint after the clinical-first-principles translation round (v13)."""
from __future__ import annotations

import hashlib
from datetime import datetime, timedelta, timezone
from pathlib import Path

ROOT = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project")
OUT = ROOT / "05_report/final_review_2026-12-17/input_fingerprint_v13.txt"

FILES = [
    "05_report/methods_manuscript.md",
    "05_report/field_reanalysis_manuscript.md",
    "05_report/check_manuscript_numbers.py",
    "05_report/validate_outputs.py",
    "05_report/final_review_2026-12-10/REVISION_DELTA_REPORT.md",
    "03_pipeline/network_activity.R",
    "03_pipeline/independent_recheck_p3.R",
    "03_pipeline/loco_claim_robustness.py",
    "03_pipeline/spikein_myeloid_to_fibroblast.R",
    "03_pipeline/make_robustness_figures.py",
    "03_pipeline/verify_tables100_102_invariant.py",
    "03_pipeline/backfill_tableS85_from_gates.py",
    "05_report/tables/TableS85_field_reanalysis_gene_verdicts.csv",
    "05_report/tables/TableS100_network_activity_differential.csv",
    "05_report/tables/TableS101_network_activity_ccs.csv",
    "05_report/tables/TableS101b_activity_consensus_rawsig_only.csv",
    "05_report/tables/TableS102_network_algorithm_concordance.csv",
    "05_report/tables/TableS103_network_activity_unit_scores_bp.csv",
    "05_report/tables/TableS109_loco_claim_robustness.csv",
    "05_report/tables/TableS109b_loco_claim_detail.csv",
    "05_report/tables/TableS110_myeloid_to_fibroblast_truth.csv",
    "05_report/tables/TableS110b_myeloid_to_fibroblast_summary.csv",
    "05_report/field_figures/FigF10_loco_claim_robustness.png",
    "05_report/field_figures/FigF11_myeloid_spikein_truth.png",
    "03_pipeline/spikein_crosscohort_mismatch.R",
    "03_pipeline/hpa_orthogonal.py",
    "03_pipeline/string_ppi_recheck.py",
    "03_pipeline/space_proxy_demo.R",
    "03_pipeline/space_matched_disease.py",
    "03_pipeline/make_prisma_registry.py",
    "03_pipeline/make_novelty_figures.py",
    "05_report/tables/TableS111_crosscohort_soup_mismatch.csv",
    "05_report/tables/TableS111b_crosscohort_mismatch_summary.csv",
    "05_report/tables/TableS112_prisma_denominator.csv",
    "05_report/tables/TableS113_hpa_orthogonal_validation.csv",
    "05_report/tables/TableS113b_hpa_dispute_genes.csv",
    "05_report/tables/TableS114_string_myeloid_recheck.csv",
    "05_report/tables/TableS115_space_proxy_demo.csv",
    "05_report/tables/TableS116_space_matched_disease.csv",
    "05_report/final_review_2026-12-17/public_resource_check_v5.md",
    "05_report/field_figures/FigF12_prisma_denominator.png",
    "05_report/field_figures/FigF13_crosscohort_soup_mismatch.png",
    "05_report/tables/TableS118_de_engine_sensitivity.csv",
    "05_report/tables/TableS118b_de_engine_gene_calls.csv",
    "05_report/tables/TableS119_annotation_reference_concordance.csv",
    "05_report/tables/TableS119b_annotation_reference_rho_matrix.csv",
    "03_pipeline/de_engine_sensitivity.R",
    "03_pipeline/annotation_reference_concordance.R",
    "05_report/tables/TableS117_benchmark_compliance.csv",
    "05_report/interactive_benchmark_explorer.html",
    "03_pipeline/make_benchmark_explorer.py",
    "reproducibility/README.md",
    "submissions/JIDInnovations/08_BenchmarkExplorer.html",
    "submissions/JIDInnovations/07_DataAvailability.md",
    "submissions/JIDInnovations/00_README_submission_checklist.md",
    "submissions/JIDInnovations/06_TableList.md",
    "submissions/JIDInnovations/checksums.txt",
    "05_report/tables/TableS120_operating_surface_by_cohort.csv",
    "05_report/tables/TableS120b_power_calibration_surface.csv",
    "05_report/tables/TableS121_claim_decision_ledger.csv",
    "05_report/tables/TableS122_evidence_ceiling_registry.csv",
    "05_report/field_figures/FigF14_decision_operating_surface.png",
    "03_pipeline/decision_operating_surface.py",
    "03_pipeline/make_operating_surface_figure.py",
    "05_report/if5plus_competitiveness_2026-12-24.md",
    "05_report/topjournal_logic_chain_narrative_refactor_2026-12-28.md",
    "05_report/story_logic_chain_v19.md",
    "05_report/clinical_first_principles_story_v20.md",
    "05_report/顶刊套路检索报告_2026-12-29.md",
    "03_pipeline/clinical_translation_v20.py",
    "03_pipeline/make_clinical_decision_flowchart.py",
    "05_report/tables/TableS123_clinical_candidate_stratification.csv",
    "05_report/tables/TableS124_decision_layer_reporting_protocol_checklist.csv",
    "05_report/field_figures/FigF15_clinical_decision_flowchart.png",
]


def main() -> None:
    now = datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds")
    lines = [f"FROZEN_AT={now}",
             "--- state after computational reinforcement (sha256 bytes) ---"]
    for rel in FILES:
        p = ROOT / rel
        if not p.exists():
            raise SystemExit(f"missing fingerprint target: {rel}")
        digest = hashlib.sha256(p.read_bytes()).hexdigest()
        lines.append(f"{digest} *{rel}")
    OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"froze {len(FILES)} files -> {OUT}")


if __name__ == "__main__":
    main()
