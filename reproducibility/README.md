# Reproducibility package — ambient-RNA correction decision layer in inflamed skin

**Status:** publicly deposited (2026-12-30) at
https://github.com/26004501-wq/bp-ambient-decision-layer (140 files,
byte-verified). The Zenodo archive DOI and corresponding-author contact remain
author-side items (`[TO BE COMPLETED BY AUTHOR]`). Ready-to-upload metadata and checksums are
included in this directory: `CITATION.cff`, `.zenodo.json`, `LICENSE` (CC BY 4.0),
`DEPLOYMENT.md` (author step-by-step deposition checklist) and `MANIFEST.sha256`
(131 code files). No URL, DOI, author name or email is fabricated.

**Scope note.** This bundle accompanies two manuscripts that share one dataset and
one code base: the companion methods manuscript (`05_report/methods_manuscript.md`)
and the cross-cohort field audit (`05_report/field_reanalysis_manuscript.md`).

## 1. Study in one paragraph

We asked whether published cell-type-specific gene claims from inflammatory-skin
scRNA-seq survive ambient-RNA correction. A 33-library bullous pemphigoid (BP)
cohort is re-analysed with raw, DecontX, reduced-mode SoupX and gene-specific
scCDC arms; a decision layer (Corrector Concordance Score, CCS) is applied to
58 claims from nine cohort arms across six diseases (BP, psoriasis, atopic
dermatitis, lichen planus, hidradenitis suppurativa, subacute cutaneous lupus).
External anchors: HPA v26.0 reference attribution, STRING v12.5 interactome
recheck, a controlled cross-cohort soup-mismatch spike-in, and a matched-disease
Visium validation (GSE206391). No new patient material, clinical variables or
wet-lab experiments were generated.

## 2. Data sources and licences

| Item | Value |
|---|---|
| BP discovery cohort | Zenodo record 10924853, DOI `10.5281/zenodo.10924853`, CC BY 4.0 (Liu 2024, PMID 39009587); 33 libraries, 95,463 cells, filtered 10x matrices only (no empty droplets) |
| Six-disease field cohort arms | GSE162183, GSE147424, GSE153760, GSE150672, GSE328048, GSE220116, GSE175990, GSE154775, GSE254542, GSE210939 |
| Spatial cohorts | GSE206391 (psoriasis/AD/lichen planus Visium, raw H5 1.0 GB), GSE334710 (scleroderma Visium) |
| Bulk arm | GSE280619 |
| Reference resources | HPA v26.0 (2026-11-11; proteinatlas.org, CC BY 4.0), STRING v12.5, OmniPath/DoRothEA/PROGENy (2026-12-17), FinnGen R11 |

Accession-level URLs, versions, licences and retrieval dates: `07_DataAvailability.md`
(submission package) and `05_report/final_review_2026-12-17/public_resource_check_v5.md`.

**Storage note (2026-12-22).** The derived code, tables and manuscripts live in
this project tree (D:). The large raw public archives (GEO `*_RAW.tar`, ~28 GB)
are held in the backup copy at
`F:/bio_backup_from_D/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project/02_public_data/`.
New downloads for this project should be placed in `F:/bp_scrna_downloads/`.

## 3. Environment

R 4.6.1; Seurat 6.0.0; SeuratObject 5.4.0; scDblFinder 1.26.9; DoubletFinder 2.0.6;
SoupX 1.6.2; decontX 1.10.0; DESeq2 1.52.0; edgeR 4.10.7; harmony 2.0.5;
decoupleR 2.17.0; UCell 2.16.0; msigdbr 26.1.1; data.table 1.17.0; Python 3.13
(figure generation, QC scripts, spatial proxy analysis; scipy/h5py/matplotlib).
Full R session info: `05_report/sessionInfo.txt`, `05_report/sessionInfo_refresh.txt`.
A `renv.lock` has not been generated (would alter the analysis environment);
package versions are pinned in Methods §2.10 and in TableS49.

## 4. Reproduction order (relative to the repository root)

```text
1. 03_pipeline/run_pipeline.R          # integration, annotation, downsampling
2. 03_pipeline/doublet_decontx.R       # pilot: doublets, DecontX/SoupX, DE stability
3. 03_pipeline/qc2_full.R              # full 33-sample cohort
4. 03_pipeline/qc2_uncertainty.R       # bootstrap / permutation / leave-one-sample-out
5. 03_pipeline/spikein_benchmark.R     # spike-in truth standard (keratin->fib, immune->ker)
6. 03_pipeline/spikein_replicates.R    # implementation seeds (TableS80)
7. 03_pipeline/power_downsampling.R    # exhaustive power-downsampling (TableS79)
8. 03_pipeline/s100a8_myeloid_regression.R   # myeloid-content probe (TableS81)
9. 03_pipeline/sccdc_arm.R             # third-corrector arm (TableS72-S73)
10. 03_pipeline/network_activity.R     # decoupleR activity layers (S100-S103)
11. 03_pipeline/network_lr_ppi.R       # LR / interactome tests (S104-S108)
12. 03_pipeline/field_s0*.R            # six-disease field audit arms (S85-S99)
13. 03_pipeline/loco_claim_robustness.py   # leave-one-cohort-arm-out (S109)
14. 03_pipeline/spikein_myeloid_to_fibroblast.R  # reverse spike-in (S110)
15. 03_pipeline/spikein_crosscohort_mismatch.R   # cross-cohort mismatch (S111)
16. 03_pipeline/hpa_orthogonal.py      # HPA v26.0 reference attribution (S113)
17. 03_pipeline/string_ppi_recheck.py  # STRING v12.5 recheck (S114)
18. 03_pipeline/space_proxy_demo.R     # GSE334710 spot-level demo (S115)
19. 03_pipeline/space_matched_disease.py  # GSE206391 matched-disease (S116)
20. 03_pipeline/de_engine_sensitivity.R       # DESeq2 vs edgeR-QL vs limma-voom (S118)
21. 03_pipeline/annotation_reference_concordance.R  # HPA v26.0 label benchmark (S119)
22. 03_pipeline/decision_operating_surface.py # power/rho operating surface + structured claim ledger (S120-S122)
23. 03_pipeline/make_operating_surface_figure.py  # FigF14
24. 05_report/check_manuscript_numbers.py     # 226 manuscript<->table checks
25. 05_report/validate_outputs.py             # output completeness
```

`05_report/tables/TableS49_parameter_registry.csv` records every parameter;
`TableS13_file_checksums.csv` records MD5s of inputs.

## 5. Output map (highlights)

| Output | Location |
|---|---|
| Claim registry and 58 verdicts | `05_report/tables/TableS84`, `TableS85` |
| Correctors, CCS, gates | `TableS54`, `S60`, `S61`, `S70`, `S71` |
| Truth standards and structure | `TableS74`–`S80`, `S110`, `S111` |
| Network/activity layers | `TableS100`–`S108` |
| External anchors | `TableS112`–`S116` |
| Reporting compliance | `TableS117` |
| Operating surface & structured decisions | `TableS120`, `S120b`, `S121`, `S122`; `FigF14` |
| Interactive explorer | `05_report/interactive_benchmark_explorer.html` |
| Manuscripts | `05_report/methods_manuscript.md`, `05_report/field_reanalysis_manuscript.md` |
| Submission package | `submissions/JIDInnovations/` |

## 6. Known constraints (unchanged, honestly disclosed)

1. The BP deposit contains filtered 10x matrices only (no empty droplets), so SoupX
   runs in reduced mode and CellBender cannot be run; no absolute contamination
   truth is claimed beyond the relative spike-in standard.
2. BP skin and BP blister samples are from different patients; HC skin and HC PBMC
   donors do not overlap (cross-sectional, not paired).
3. No clinical covariates exist in the public deposit.
4. Per-sample downsampling caps (3,000 cells, 1,500 for the 116-library AD cohort)
   are applied for comparability and disclosed.
5. Two of fourteen benchmark-reporting criteria are partial (public repository
   URL; curated matrices not re-deposited) and one is not assessed (peak memory);
   see TableS117.

## 7. Ethics

Secondary analysis of publicly available de-identified data; no new ethics approval
required. Original approvals are described in the source publications.

## 8. Contact

Corresponding author: [TO BE COMPLETED BY AUTHOR]
Public code repository: https://github.com/26004501-wq/bp-ambient-decision-layer
Archived code DOI: [TO BE COMPLETED BY AUTHOR] (Zenodo deposition pending)

See `DEPLOYMENT.md` for the exact four-place backfill once the repository and
Zenodo archive are live (TableS117 C10, this README, CITATION.cff, .zenodo.json).
