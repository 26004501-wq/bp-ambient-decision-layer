#!/usr/bin/env python3
"""Validate that all expected analysis outputs exist and are non-empty."""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
expect = [
    "01_literature/pubmed_hits.json",
    "01_literature/literature_matrix.csv",
    "01_literature/literature_summary.md",
    "02_public_data/geo_datasets.csv",
    "02_public_data/paper_accessions.json",
    "02_public_data/field_reanalysis_protocol.md",
    "05_report/field_reanalysis_paper_framework.md",
    "03_pipeline/run_pipeline.R",
    "03_pipeline/sample_sheet_template.csv",
    "03_pipeline/power_downsampling.R",
    "03_pipeline/spikein_replicates.R",
    "03_pipeline/s100a8_myeloid_regression.R",
    "03_pipeline/group_confound_check.R",
    "05_report/研究方案_文献与创新点.md",
    "05_report/论文框架与图表图例.md",
    "05_report/tables/TableS79_power_downsampling.csv",
    "05_report/tables/TableS79_power_downsampling_summary.csv",
    "05_report/tables/TableS80_spikein_replicates.csv",
    "05_report/tables/TableS80_spikein_replicates_summary.csv",
    "05_report/tables/TableS81_s100a8_myeloid_regression.csv",
    "05_report/tables/TableS81b_s100a8_myeloid_per_sample.csv",
    "05_report/tables/TableS82_group_depth_composition.csv",
    "05_report/tables/TableS82_group_depth_composition_summary.csv",
    "05_report/tables/TableS83_skin_only_background.csv",
    "05_report/tables/TableS83_skin_only_contamination.csv",
    "05_report/tables/TableS83_skin_only_background_comparison.csv",
    "05_report/tables/TableS84_field_reanalysis_registry.csv",
    "05_report/tables/TableS85_field_reanalysis_gene_verdicts.csv",
    "05_report/tables/TableS86_field_s04_gse147424_proxy.csv",
    "05_report/tables/TableS87_field_s12_gse254542_gate.csv",
    "05_report/tables/TableS88_field_s08_gse220116_gate.csv",
    "05_report/tables/TableS89_field_s13_gse210939_gate.csv",
    "05_report/tables/TableS91_field_s06_gse150672_gate.csv",
    "05_report/tables/TableS92_field_s09s10_hs_replication.csv",
    "05_report/tables/TableS93_field_s07_gse328048_gate.csv",
    "05_report/tables/TableS94_field_s07_per_library_expression.csv",
    "05_report/tables/TableS95_field_s07_presence_summary.csv",
    "05_report/tables/TableS96_field_s07_lyz_ambient_probe.csv",
    "05_report/tables/TableS96b_field_s07_lyz_probe_correlations.csv",
    "05_report/tables/TableS97_field_s12_ccl19_subset_gate.csv",
    "05_report/tables/TableS98_field_s12_ccl19_subset_proportions.csv",
    "05_report/tables/TableS99_field_s13_isg_subset_gate.csv",
    "02_public_data/field_reanalysis_protocol.md",
    "05_report/field_reanalysis_paper_framework.md",
    "05_report/field_reanalysis_manuscript.md",
    "05_report/tables/TableS70_ccs_bootstrap_ci.csv",
    "05_report/tables/TableS74b_per_type_silhouette.csv",
]
res = ROOT / "04_results" / "public_pilot" / "results"
fig = ROOT / "04_results" / "public_pilot" / "figures"
if res.exists():
    expect += [f"04_results/public_pilot/results/{n}" for n in [
        "qc_per_sample.csv", "cluster_annotation.csv", "cell_proportions.csv",
        "pseudobulk_DE_top.csv", "gsva_hallmark_pseudobulk.csv",
        "cellchat_communication.csv", "patient_state_scores.csv"]]
if fig.exists():
    expect += [f"04_results/public_pilot/figures/{n}" for n in [
        "qc_retention.png", "umap_celltype.png", "marker_dotplot.png",
        "cell_proportions.png", "cellchat_circle.png"]]

missing = []
for rel in expect:
    p = ROOT / rel
    if not p.exists() or p.stat().st_size == 0:
        missing.append(rel)
        print(f"MISSING/EMPTY: {rel}")
    else:
        print(f"OK {rel} ({p.stat().st_size/1024:.1f} KB)")
print(f"\n{len(expect)-len(missing)}/{len(expect)} outputs present")
sys.exit(1 if missing else 0)
