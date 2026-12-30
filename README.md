# Ambient-RNA correction decision layer in inflamed skin

Reproducible analysis code and the `correctorCheck` R package (v0.1.0) accompanying
the methods manuscript *"Ambient RNA correction reshapes single-cell
differential-expression conclusions in inflamed skin: a reproducible benchmark
quantifying cell-type, sample-size, protocol and corrector dependence"* and its
companion cross-cohort field audit.

**Contents** (131 code files, SHA-256 verified via `reproducibility/MANIFEST.sha256`):

- `03_pipeline/` — R 4.6.1 and Python 3.13 analysis scripts, the `correctorCheck`
  R package (`03_pipeline/correctorCheck/`, GPL-3), and the pure-R local scCDC
  adaptation required by the third-corrector arm.
- `05_report/check_manuscript_numbers.py`, `05_report/validate_outputs.py` —
  deterministic manuscript↔table consistency and output-completeness checks.
- `reproducibility/` — `README.md` (reproduction order, environment, data sources),
  `DEPLOYMENT.md`, `LICENSE` (CC BY 4.0), `CITATION.cff`, `.zenodo.json`,
  `MANIFEST.sha256`.

**Verify integrity** from the repository root:

```bash
sha256sum -c reproducibility/MANIFEST.sha256
```

**Path adaptation.** Analysis scripts hard-code an absolute `root` / `ROOT`
constant pointing to the original authoring directory
(`D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project`). To reproduce, set that
constant to the directory containing `03_pipeline/` and `05_report/` after cloning;
all relative paths beneath it are unchanged. This is a portability note, not a
hidden dependency: no script reads anything outside the project tree.

**Licensing.** Code and `correctorCheck` are released under CC BY 4.0 (see
`LICENSE`); the `correctorCheck` R package itself is GPL-3; third-party upstream
scCDC sources under `03_pipeline/_deps/` retain their original licences and are
excluded from this bundle.

**Data.** No human-subject or raw sequencing data are included. All inputs are
public deposits (Zenodo record 10924853; GEO accessions listed in
`reproducibility/README.md` §2).

**Repository / Zenodo DOI.** Public repository:
https://github.com/26004501-wq/bp-ambient-decision-layer (140 files,
byte-verified against `reproducibility/MANIFEST.sha256`). The author list and
Zenodo DOI placeholders (`[TO BE COMPLETED BY AUTHOR]`) in
`reproducibility/CITATION.cff` and `reproducibility/.zenodo.json` remain
author-side items to complete upon Zenodo deposition. See
`reproducibility/DEPLOYMENT.md` §4 for the exact four-place backfill.
