#!/usr/bin/env python3
"""One-time v13 full-audit corrections.

Applies exact, asserted replacements to the manuscript and submission documents.
Every replacement must be found exactly once; the script fails loudly otherwise.
"""
from __future__ import annotations

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MAN = ROOT / "05_report" / "methods_manuscript.md"
PKG = ROOT / "submissions" / "JIDInnovations"
README = PKG / "00_README_submission_checklist.md"
COVER = PKG / "02_CoverLetter.md"
DATA = PKG / "07_DataAvailability.md"
AUTHOR = PKG / "04_AuthorInfo_PLACEHOLDER.md"


def apply(path: Path, pairs: list[tuple[str, str]]) -> None:
    text = path.read_text(encoding="utf-8")
    for old, new in pairs:
        n = text.count(old)
        if n != 1:
            raise SystemExit(f"{path.name}: expected 1 occurrence, found {n}: {old[:90]!r}")
        text = text.replace(old, new)
    path.write_text(text, encoding="utf-8")
    print(f"{path.name}: {len(pairs)} replacements applied")


man_pairs = [
    ("**Running title:** Ambient RNA DE-stability benchmark in BP scRNA-seq",
     "**Running title:** Ambient RNA benchmark in BP scRNA-seq"),
    ("Doublet detectors agreed on only 9% of called cells.",
     "Doublet-detector overlap was 9% of the union (Jaccard 0.091)."),
    ("The Corrector Concordance Score formalised this dependence across four cohorts with bootstrap intervals.",
     "The Corrector Concordance Score formalised this dependence across three disease cohorts with bootstrap intervals."),
    ("two atopic-dermatitis cohorts were added from GSE147424 and GSE153760 [14].",
     "atopic-dermatitis cohorts were added from GSE147424 [14] and GSE153760 [24]."),
    (
        "CCS was computed in two disease cohorts with two full correction arms each: the BP discovery subset "
        "(DecontX + reduced-mode SoupX; 1,194 keratinocyte and 60 fibroblast raw-significant genes) and a second "
        "atopic-dermatitis cohort with raw 10x matrices (GSE153760; AD1-8 lesional and HC1-7 healthy skin, 60,584 "
        "cells after coarse annotation; DecontX + reduced-mode SoupX; 309 keratinocyte and 14 fibroblast "
        "raw-significant genes).",
        "CCS was computed in three disease cohorts with two full correction arms each: the BP discovery subset "
        "(DecontX + reduced-mode SoupX; 1,194 keratinocyte and 60 fibroblast raw-significant genes), an "
        "atopic-dermatitis cohort (GSE153760; AD1-8 lesional and HC1-7 healthy skin, 60,584 cells after coarse "
        "annotation; DecontX + reduced-mode SoupX; 309 keratinocyte and 14 fibroblast raw-significant genes), and "
        "a psoriasis cohort (below). The GSE153760 data are per-sample MEX count matrices supplied as GEO "
        "supplementary files [24]; they are not raw Cell Ranger outputs with empty droplets, so the SoupX arm "
        "remains reduced-mode in this cohort.",
    ),
    (
        "using the weighted-sum statistic (W_SUM; chosen because per-gene MLM is collinearity-limited when 3,714 "
        "TF sets meet 7 samples). Prior-knowledge networks were MSigDB Hallmark (50 pathways) and MSigDB C3 "
        "regulatory target sets (3,714 TF sets) via msigdbr v26.1.1 [13]",
        "using the weighted-sum statistic (W_SUM; chosen because per-gene MLM is collinearity-limited with "
        "thousands of TF sets and seven samples). Prior-knowledge networks were MSigDB Hallmark (50 pathways) "
        "and MSigDB C3 regulatory target sets (3,714 sets available; 3,684 entered the analysis after "
        "shared-gene filtering) via msigdbr v26.1.1 [13]",
    ),
    (
        "A psoriasis cohort (GSE162183; Psor1-3 lesional and Ctrl1-3 healthy skin, 24,234 cells; DecontX + "
        "reduced-mode SoupX with a manually set contamination fraction of 0.05, because autoEstCont found no "
        "non-expressing cells in this small 3+3 design; 2,839 keratinocyte and 1,245 fibroblast raw-significant "
        "genes) provides a fourth arm set.",
        "A psoriasis cohort (GSE162183; Psor1-3 lesional and Ctrl1-3 healthy skin, 24,234 cells; DecontX + "
        "reduced-mode SoupX with a manually set contamination fraction of 0.05, because autoEstCont found no "
        "non-expressing cells in this small 3+3 design; 2,839 keratinocyte and 1,245 fibroblast raw-significant "
        "genes) provides a third two-corrector arm set.",
    ),
    (
        "On the discovery subset we recomputed the stability metrics under five preprocessing settings: "
        "doublets retained vs removed, combined with per-library downsampling caps of 3,000, 1,000, 500 cells "
        "or no cap.",
        "On the discovery subset we recomputed the stability metrics under five preprocessing settings: the "
        "primary doublets-kept cap-3,000 run, a doublets-removed cap-3,000 run, and doublets-kept caps of 1,000, "
        "500 and unlimited cells.",
    ),
    (
        "conservative SoupX retained all three (S100A8 +4.67, S100A9 +5.88, IFI27 +2.78).",
        "conservative SoupX retained all three (S100A8 +4.55, S100A9 +6.24, IFI27 +2.78; TableS54).",
    ),
    (
        "Permutation confirms the cell-type difference in BP (mean CCS 0.683 vs 0.918; p = 1×10⁻⁴) and AD "
        "(0.714 vs 0.892; p = 0.019), not psoriasis (0.923 vs 0.931; p = 0.33);",
        "Permutation (TableS64) confirms the cell-type difference in BP (mean CCS 0.683 vs 0.918; p = 1×10⁻⁴) "
        "and AD (0.714 vs 0.892; p = 0.019), not psoriasis (0.923 vs 0.931; p = 0.33);",
    ),
    (
        "whereas immune RNA spiked into keratinocytes was essentially untouched (62.5% → 62.5% at 5%; 91.5% "
        "→ 91.5% at 20%)",
        "whereas immune RNA spiked into keratinocytes was essentially untouched (63.7% → 62.5% at 5%; 91.7% "
        "→ 91.5% at 20%)",
    ),
    (
        "Across five preprocessing settings (doublets retained/removed × downsampling caps 3,000/1,000/500/"
        "unlimited), keratinocyte metrics",
        "Across five preprocessing settings (primary cap 3,000; doublets removed at cap 3,000; caps 1,000/500/"
        "unlimited with doublets kept), keratinocyte metrics",
    ),
    (
        "BP fibroblast CCS was 0.696 (95% CI 0.634–0.759) from 56 raw-significant genes, BP keratinocyte 0.953 "
        "(0.943–0.962) from 1,126, psoriasis 0.957/0.949 and AD keratinocyte 0.927 (TableS70).",
        "BP fibroblast CCS was 0.696 (95% CI 0.634–0.759) from the 56-gene raw∩corrected intersection denominator "
        "(§3.8; the unified raw-only denominator is 60 genes), BP keratinocyte 0.953 (0.943–0.962) from 1,126 "
        "genes (versus 1,194 under the unified denominator), psoriasis 0.957/0.949 and AD keratinocyte 0.927 "
        "(TableS70).",
    ),
    (
        "between BP-IgG-treated keratinocyte bulk RNA-seq (GSE280619) and our skin keratinocyte pseudobulk DE,",
        "between BP-IgG-treated keratinocyte bulk RNA-seq (GSE280619 [25]) and our skin keratinocyte pseudobulk DE,",
    ),
    (
        "GSE147424 (atopic dermatitis; PMID 32035984) and GSE153760 (atopic dermatitis, raw counts); the external "
        "bulk dataset is available under GEO accession GSE280619.",
        "GSE147424 (atopic dermatitis; PMID 32035984) and GSE153760 (atopic dermatitis; per-sample MEX matrices; "
        "PMID 32344053 [24]); the external bulk dataset is GSE280619 (PMID 40769980 [25]).",
    ),
    (
        "are provided as supplementary tables TableS15–S73 in the project repository (`05_report/tables/`; "
        "numbering contains a reserved gap at S62 for a pending table whose results are merged into TableS60/S61), "
        "together with a dataset datasheet (TableS32), a parameter registry (TableS49) and file checksums (TableS13).",
        "are provided in the project repository (`05_report/tables/`). Tables intended for journal submission are "
        "TableS13, S15, S28–S30, S32–S39, S49, S51–S61 and S63–S73 (numbering retains historical gaps at S31, S50 "
        "and S62; the S62 results are merged into TableS60/S61); earlier exploratory and superseded tables remain "
        "in the repository as audit files and are not part of the submission (see `06_TableList.md`). TableS32 is "
        "the dataset datasheet, TableS49 the parameter registry and TableS13 the file checksums.",
    ),
    (
        "23. Schroeder L, Gerber S, Ruffini N. Benchmarking ambient RNA removal across droplet and well-plate "
        "platforms reveals artificial count generation as a critical failure mode of scAR and CellClear. "
        "*bioRxiv*. 2026. doi:10.64898/2026.04.08.717130 (preprint).",
        "23. Schroeder L, Gerber S, Ruffini N. Benchmarking ambient RNA removal across droplet and well-plate "
        "platforms reveals artificial count generation as a critical failure mode of scAR and CellClear. "
        "*bioRxiv*. 2026. doi:10.64898/2026.04.08.717130 (preprint).\n"
        "24. Rojahn TB, Vorstandlechner V, Krausgruber T, et al. Single-cell transcriptomics combined with "
        "interstitial fluid proteomics defines cell type-specific immune regulation in atopic dermatitis. "
        "*Journal of Allergy and Clinical Immunology*. 2020;146(5):1056–1069. PMID: 32344053. "
        "doi:10.1016/j.jaci.2020.03.041.\n"
        "25. Bao L, Guerrero-Juarez CF, Li J, et al. IgG autoantibodies in bullous pemphigoid induce a pathogenic "
        "MyD88-dependent pro-inflammatory response in keratinocytes. *Nature Communications*. 2025;16(1):7254. "
        "PMID: 40769980. doi:10.1038/s41467-025-62495-2.",
    ),
    (
        "**[dataset]** Zenodo record 10924853. Single-cell transcriptomics analysis of bullous pemphigoid. "
        "DOI: 10.5281/zenodo.10924853.",
        "**[dataset]** Hospital for Skin Diseases, Shandong First Medical University. The single cell RNA sequencing "
        "of Bullous Pemphigoid. Zenodo record 10924853, version v1 (2024). DOI: 10.5281/zenodo.10924853.",
    ),
    (
        "**[dataset]** GEO GSE162183. Single cell transcriptional zonation of human psoriasis skin. "
        "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162183.",
        "**[dataset]** Gao Y, Yao X, Zhai Y, et al. Single cell transcriptional zonation of human psoriasis skin. "
        "GEO GSE162183 (2021). https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162183.",
    ),
    (
        "**[dataset]** GEO GSE147424. Single-cell transcriptome analysis of human skin in atopic dermatitis. "
        "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147424.",
        "**[dataset]** He H, Suryawanshi H, Morozov P, et al. Single-cell transcriptome analysis of human skin in "
        "atopic dermatitis. GEO GSE147424 (2020). "
        "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147424.",
    ),
    (
        "**[dataset]** GEO GSE153760. Atopic dermatitis single-cell RNA-seq (raw 10x matrices). "
        "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE153760.",
        "**[dataset]** Rojahn TB, Vorstandlechner V, Krausgruber T, et al. Single-cell transcriptomics combined with "
        "interstitial fluid proteomics defines cell type-specific immune regulation in atopic dermatitis. GEO "
        "GSE153760, per-sample MEX supplementary matrices (2020). "
        "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE153760.",
    ),
    (
        "**[dataset]** GEO GSE280619. BP-IgG-treated keratinocyte bulk RNA-seq. "
        "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE280619.",
        "**[dataset]** Kyle A (depositor); Bao L, Guerrero-Juarez CF, Li J, et al. Bulk RNA-seq of primary "
        "keratinocytes treated with IgG from patients with bullous pemphigoid or controls. GEO GSE280619 (2024). "
        "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE280619.",
    ),
    (
        "**[dataset]** FinnGen R11 bullous pemphigoid GWAS summary statistics. https://www.finngen.fi/en/access_results.",
        "[dataset] FinnGen Consortium. FinnGen R11 bullous pemphigoid GWAS summary statistics (2024). "
        "https://www.finngen.fi/en/access_results.",
    ),
    (
        "Supplementary tables TableS15–S73 are supplied separately (see Data availability statement). TableS13 "
        "contains MD5 checksums; TableS49 the parameter registry; TableS54/S60/S61/S63–S66 the two-corrector "
        "comparison, CCS summaries, gene-feature analysis, permutation tests and matched-contamination "
        "sensitivity; TableS67–S69 count integrity and identity/marker stability; TableS70/S71 CCS bootstrap "
        "intervals and decision-gate coverage; TableS72/S73 the third-corrector (scCDC) arm.",
        "The submitted supplementary set is TableS13, S15, S28–S30, S32–S39, S49, S51–S61 and S63–S73 (see Data "
        "availability statement and `06_TableList.md`). TableS13 contains MD5 checksums; TableS49 the parameter "
        "registry; TableS54/S60/S61/S63–S66 the two-corrector comparison, CCS summaries, gene-feature analysis, "
        "permutation tests and matched-contamination sensitivity; TableS67–S69 count integrity and "
        "identity/marker stability; TableS70/S71 CCS bootstrap intervals and decision-gate coverage; TableS72/S73 "
        "the third-corrector (scCDC) arm. Earlier exploratory and superseded files remain in the repository for "
        "audit but are not part of the journal submission.",
    ),
    (
        "while S100A8 log2FC rose from +4.54 to +9.47—DecontX's 36.7% is not reproduced by calibration matching.",
        "while corrected S100A8 log2FC rose from +4.54 to +9.47 against a raw +4.17—DecontX's 36.7% is not "
        "reproduced by calibration matching.",
    ),
    (
        "Supplementary material is restricted to large tables that cannot be typeset (TableS15–S73). Full "
        "Materials and Methods, Figures 1–4 and routine-sized tables are included in the main manuscript.",
        "The supplementary set comprises the large tables listed in §12; their filenames and audit status are "
        "indexed in `06_TableList.md`. Full Materials and Methods, Figures 1–4 and routine-sized tables are "
        "included in the main manuscript.",
    ),
]

apply(MAN, man_pairs)

# Remove the internal end-of-manuscript note; its content is preserved in the
# submission README and the v13 audit report.
text = MAN.read_text(encoding="utf-8")
marker = "\n---\n\n**Note to author (remove before submission):**"
if marker not in text:
    raise SystemExit("manuscript end note marker not found")
MAN.write_text(text.split(marker)[0].rstrip() + "\n", encoding="utf-8")
print("manuscript end note removed")

readme_pairs = [
    ("**Manuscript version:** v10 (2026-12-05) — strict dual-expert review revision",
     "**Manuscript version:** v13 (2026-12-05) — full audit and format revision"),
    ("`02_CoverLetter.md` — one page, clinical framing, updated v10 numbers",
     "`02_CoverLetter.md` — one page, clinical framing, updated v13 numbers"),
    (
        "- `PreSubmission_Review_Report_v6_and_response.md` — earlier review round (retained for audit)\n"
        "- `P2a_P2c_Execution_Plan_MR_LINCS.md` — future-work plan (not for submission)\n",
        "Earlier working documents (review report, execution plan, source-code copy) are kept in "
        "`../_internal/` and are **not** part of this upload package.\n",
    ),
    ("- [x] Abstract: **190 words, unstructured (no headings)** — journal limit is 200 words",
     "- [x] Abstract: **193 words, unstructured (no headings)** — journal limit is 200 words"),
    ("- [x] References numbered with PMID/DOI (23 + 6 `[dataset]` entries)",
     "- [x] References numbered with PMID/DOI (25 + 6 `[dataset]` entries)"),
    ("- [ ] `checksums.txt` regenerated after all edits",
     "- [x] `checksums.txt` regenerated for v13 (regenerate again after author edits)"),
    ("**Status:** ready for author completion of the four blocking items; not yet ready to upload.",
     "## v13 full-audit fixes applied\n\n"
     "1. Fixed cross-document number conflicts: SoupX S100A8/S100A9 log2FC now matches TableS54; gate sensitivity "
     "range matches TableS71; Fig. 2 legend states raw and corrected S100A8 values.\n"
     "2. Corrected dataset attribution: GSE153760 is Rojahn et al. 2020 per-sample MEX matrices (not raw Cell "
     "Ranger output); GSE280619 is Bao et al. 2025; added references [24]–[25] and completed `[dataset]` entries "
     "with depositor, title, repository, year and persistent identifier.\n"
     "3. Abstract now says CCS was evaluated in three disease cohorts, not four; doublet concordance is stated as "
     "Jaccard of the union.\n"
     "4. Clarified denominator differences (56 intersection vs 60 unified genes; 1,126 vs 1,194) and C3 set counts "
     "(3,714 available / 3,684 analysed); ablation now reports the exact five settings.\n"
     "5. Renamed activity tables/columns from legacy `progeny`/`dorothea` labels to `hallmark`/`c3_tft` and "
     "documented the local MSigDB networks.\n"
     "6. Table index now separates submitted tables from repository audit files; manuscript, Data Availability "
     "and TableList use the same explicit table set.\n"
     "7. Removed the internal author note from the manuscript body; kept all blocking items in this checklist and "
     "the separate Author Details document. HTML language attribute corrected to `en`.\n"
     "8. Parameter registry extended to every script named in Code availability; checksums now cover nested "
     "scripts recursively. All Python scripts compile and all 55 R scripts parse.\n\n"
     "**Status:** ready for author completion of the four blocking items; not yet ready to upload."),
]
apply(README, readme_pairs)

cover_pairs = [
    ("four immediately usable outputs", "five immediately usable outputs"),
    (
        "whereas CCL26 and TNC were robust under both, both cohort protocols and both diseases tested.",
        "whereas CCL26 and TNC were robust under both correctors, both cohort protocols and in BP and psoriasis.",
    ),
    ("giving an empirical red line for heavily handled specimens.",
     "giving a dataset-specific warning range for heavily handled specimens."),
]
apply(COVER, cover_pairs)

data_pairs = [
    ("- Atopic dermatitis (raw 10x MEX, two-corrector CCS): GEO GSE153760 (PMID 32035984).",
     "- Atopic dermatitis (per-sample MEX count matrices supplied as GEO supplementary files, two-corrector CCS): "
     "GEO GSE153760 (PMID 32344053)."),
    ("- External bulk: GEO GSE280619.", "- External bulk: GEO GSE280619 (PMID 40769980)."),
    (
        "- All processed supplementary tables: TableS13-S73 (S62 reserved; 06_TableList.md), including CCS "
        "permutation tests (S64), FinnGen R11 BP cis-lookup (S65), SoupX matched-contamination sensitivity (S66), "
        "count integrity and identity/marker stability (S67-S69), CCS bootstrap intervals and decision-gate "
        "coverage (S70-S71), and the third-corrector scCDC arm (S72-S73).",
        "- Submitted supplementary tables: TableS13, S15, S28-S30, S32-S39, S49, S51-S61 and S63-S73 "
        "(historical gaps at S31, S50 and S62; see 06_TableList.md). Earlier exploratory and superseded tables "
        "remain in the repository as audit files and are not part of this submission. The submitted set includes "
        "CCS permutation tests (S64), FinnGen R11 BP cis-lookup (S65), SoupX matched-contamination sensitivity "
        "(S66), count integrity and identity/marker stability (S67-S69), CCS bootstrap intervals and decision-gate "
        "coverage (S70-S71), and the third-corrector scCDC arm (S72-S73).",
    ),
    (
        "All analysis scripts are under 03_pipeline/ (script index in manuscript §5; parameters in TableS49; "
        "checksums in TableS13),",
        "All analysis scripts are under 03_pipeline/ (script index in manuscript §5; parameters in TableS49; "
        "checksums in TableS13 cover all nested scripts). Inputs were obtained as 33 raw ZIPs from Zenodo record "
        "10924853, dense/MEX matrices from the GEO accessions above, and FinnGen R11 summary statistics; "
        "preprocessing and correction settings are registered in TableS49 and described in Methods §2.",
    ),
]
apply(DATA, data_pairs)

author_pairs = [
    ("| Short title (≤45 characters) | [to be provided] |",
     "| Short title (≤45 characters) | Ambient RNA benchmark in BP scRNA-seq |"),
]
apply(AUTHOR, author_pairs)

print("v13 text corrections complete")
