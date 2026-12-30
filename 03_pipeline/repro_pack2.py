"""Reviewer-round reproducibility upgrade (post P0/P1/P2 execution).

Generates / refreshes:
  - TableS13_file_checksums.csv      FULL rebuild: 33 raw ZIPs + ALL pipeline
                                     scripts + manuscript + all supplementary
                                     tables (previous version backed up)
  - TableS49_parameter_registry.csv  one row per analysis: script, seed,
                                     key parameters, software versions used
  - sessionInfo_refresh.txt          full R session info with every package
                                     version and platform details
No original data are modified.
"""
from __future__ import annotations
import csv
import datetime
import hashlib
import subprocess
from pathlib import Path

ROOT = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project")
ZIP_DIR = ROOT / "02_public_data" / "zenodo_hra005922"
TAB = ROOT / "05_report" / "tables"
PIPE = ROOT / "03_pipeline"
RSCRIPT = "D:/R/R-4.6.1/bin/Rscript.exe"


def md5(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def rel(p: Path) -> str:
    return p.relative_to(ROOT).as_posix()


def build_checksums() -> None:
    old = TAB / "TableS13_file_checksums.csv"
    backup = TAB / "TableS13_v20261203_previous.csv"
    if old.exists() and not backup.exists():
        old.replace(backup)
    rows = []
    for z in sorted(ZIP_DIR.glob("*.zip")):
        rows.append({"file": rel(z), "size_bytes": z.stat().st_size, "md5": md5(z)})
    for p in sorted(p for p in PIPE.rglob("*") if p.is_file() and p.suffix in {".R", ".py", ".sh"}):
        rows.append({"file": rel(p), "size_bytes": p.stat().st_size, "md5": md5(p)})
    extras = [
        ROOT / "05_report" / "methods_manuscript.md",
        ROOT / "05_report" / "补充实验执行汇总.md",
        ROOT / "05_report" / "overview.md",
        ROOT / "03_pipeline" / "sample_sheet_full.csv",
        ROOT / "03_pipeline" / "sample_sheet_full_relative.csv",
    ]
    for p in extras:
        if p.exists():
            rows.append({"file": rel(p), "size_bytes": p.stat().st_size, "md5": md5(p)})
    # supplementary tables (exclude the checksum table itself and its backups)
    for p in sorted(TAB.glob("*.csv")):
        if p.name.startswith("TableS13"):
            continue
        rows.append({"file": rel(p), "size_bytes": p.stat().st_size, "md5": md5(p)})
    with old.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["file", "size_bytes", "md5"])
        w.writeheader()
        w.writerows(rows)
    print(f"TableS13 rebuilt: {len(rows)} rows")


PARAMS = [
    # analysis, script, key parameters (seed / thresholds / versions)
    ("Preprocessing & annotation (both cohorts)", "run_pipeline.R",
     "QC: genes 200-8000, UMI>=500, mito<=20%; downsample<=3000 cells/library (seed 42); "
     "LogNormalize 1e4; 2000 HVG (vst); 30 PCs; Harmony 2.0.5 (group.by.vars=sample); "
     "clustering resolution 0.8; annotation AddModuleScore; Seurat 6.0.0 / R 4.6.1"),
    ("Discovery-subset QC2 (doublet + ambient)", "doublet_decontx.R",
     "scDblFinder 1.26.9 (samples=sample_id, dbr=NULL); DecontX 1.10.0 (z=celltype, maxIter=300, seed 42); "
     "13 libraries, 36191 cells"),
    ("Full-cohort QC2", "qc2_full.R",
     "scDblFinder 1.26.9 per-sample; DecontX 1.10.0 cohort-wide (z=celltype, maxIter=300, seed 42); "
     "downsample<=3000/library; 33 libraries, 95463 cells"),
    ("Full-cohort pseudobulk DE + stability", "qc2_full_de.R",
     "DESeq2 1.52.0, design ~group (BP vs HC), skin keratinocyte/fibroblast pseudobulk, "
     "min 4 pseudobulk/group, genes>=10 counts, BH FDR<0.05; metrics: Spearman rho (lfc), "
     "significance retention"),
    ("Sample-level uncertainty", "qc2_uncertainty.R",
     "B=200 bootstrap, P=200 label permutations, LOSO 13 skin samples; PSOCK 4 workers; "
     "clusterSetRNGStream iseed=42; DESeq2 1.52.0 identical settings"),
    ("Spike-in truth benchmark", "spikein_lite.R",
     "skin subset <=150 cells/library (1950 cells; 288 fib + 1331 ker targets, seed 42); "
     "spike fractions 0/5/10/20% of target UMI; source = top-1000 keratin / immune genes; "
     "DecontX maxIter=50 (spike-in-specific); 4-worker PSOCK; DE false positives at 20%"),
    ("Parameter ablation", "ablation_matrix.R",
     "5 settings: primary doublets-kept cap 3000; doublets-removed cap 3000; "
     "doublets-kept caps 1000/500/unlimited; discovery subset; identical DE settings; seed 42"),
    ("Second doublet detector", "doubletfinder_compare.R",
     "DoubletFinder 2.0.6: pN=0.25, pK=0.01, nExp=2171; discovery subset; Jaccard vs scDblFinder"),
    ("Psoriasis transferability", "psoriasis_transfer.R / psoriasis_concordance.R",
     "GSE162183 dense tab matrix, 24234 cells; de novo Seurat clustering + coarse marker "
     "annotation (4 lineages); DecontX maxIter=300; Spearman rho vs BP skin ranking"),
    ("Bulk direction audit", "bulk_direction_check.py",
     "GSE280619 BP-IgG keratinocyte bulk edgeR LFCs vs scRNA keratinocyte pseudobulk LFC; "
     "12085 overlapping genes; Spearman rho + direction agreement"),
    ("scTCR clonal sharing (paper route)", "run_igblast.sh / filter_airr.py / clonal_sharing_airr.py",
     "IgBlast 1.22.0 (-outfmt 19, IMGT germline); productive CDR3-AA types; Jaccard + "
     "Morisita-Horn; 6 runs, 1830496 reads"),
    ("Functional-activity stability", "decoupler_activity.R",
     "decoupleR 2.17.0 W_SUM; MSigDB Hallmark (50 pathways) and C3 TFT (3714 available / 3684 analysed) via msigdbr 26.1.1; TablesS55-S56"),
    ("DE effect-size intervals", "de_ci_rebuild.R",
     "DESeq2 1.52.0; 95% CIs for log2 fold changes used in gene-level robustness verdicts"),
    ("Batch-structure validation", "batch_effect_metrics.R",
     "12000-cell 30-NN Harmony mixing; pseudobulk PCA/PERMANOVA (999 permutations); TablesS51/S53"),
    ("Random-seed sensitivity", "seed_sensitivity.R",
     "seeds 42/123/777; three denominators documented (rowSums>0, intersection 56 genes, unified 60 genes); TableS52"),
    ("UCell signature sensitivity", "ucell_sensitivity.R",
     "UCell 2.16.0 rank-based scoring; discovery subset; TableS57"),
    ("CCS aggregation and key genes", "ccs_summary.R / correctorCheck::compute_ccs",
     "two-corrector arms in BP/AD/PSO; robust/tool-specific/erased; TablesS60/S61/S61b"),
    ("CCS gene-feature analysis", "ccs_features.R",
     "raw |log2FC| by CCS class and cell type; TablesS63/S63b"),
    ("AD two-corrector arm", "ad_ccs.R",
     "GSE153760 per-sample MEX matrices (AD1-8 vs HC1-7); DecontX + SoupX reduced mode; TablesS60/S61"),
    ("Psoriasis two-corrector arm", "psoriasis_ccs.R",
     "GSE162183 (3+3); DecontX + SoupX fixed rho=0.05; TablesS60/S61"),
    ("Second corrector (SoupX reduced mode)", "soupx_compare.R",
     "SoupX 1.6.2: filtered matrix as tod and toc, deterministic soup profile, "
     "setClusters from celltype labels, autoEstCont rho=0.01, adjustCounts "
     "method=subtraction roundToInt=TRUE; unified raw-only significant-gene denominator"),
    ("Matched-contamination sensitivity", "soupx_matched_rho.R",
     "SoupX rho fixed at 0.01 / 0.05 / 0.07 on identical matrix, clusters and DE; "
     "rho=0.07 approximates DecontX mean pilot contamination 0.0704; TableS66"),
    ("CCS permutation test", "ccs_permtest.R / correctorCheck::test_ccs_diff",
     "B=10000 label permutations over pooled raw-significant genes, group sizes preserved, "
     "two-sided p=(1+#{|perm|>=|obs|})/(B+1), seed=42; TableS64"),
    ("FinnGen BP cis-lookup", "cis_lookup.py",
     "FinnGen R11 BP (701 cases/218066 controls); +/-500 kb around GRCh38 gene bodies; "
     "46276 variants across six loci, Bonferroni threshold ~1.1e-6; TableS65"),
    ("Count integrity and identity audit", "downstream_integrity.R",
     "Raw vs DECON vs SoupX reduced-mode matrices; count-increase positions, housekeeping/"
     "keratin/immune panels; 2000-HVG centroid label recovery; top50 marker Jaccard; TablesS67-S69"),
    ("CCS uncertainty and gate coverage", "ccs_decision_calibration.py",
     "Gene bootstrap B=2000 seed=42 for CCS means; effect-size consensus reference "
     "(|lfc|>=0.5, concordant sign) for dual-gate sensitivity/false erasure; TablesS70-S71"),
    ("Third corrector (scCDC)", "sccdc_arm.R",
     "scCDC v1.4 applied per skin sample (7 x 3000 cells); two Rcpp entropy helpers replaced by "
     "algebraically identical pure-R tabulate functions; hyphenated identity labels; TablesS72-S73"),
    ("Q1 structural metrics", "q1_structural_metrics.R",
     "36,191-cell pilot; stratified 4,999-cell subsample; 2000 HVG, 30 PCs (irlba); "
     "silhouette width, 30-NN purity and overlap with raw neighbourhood; 4 marker panels; TablesS74-S75"),
    ("Q1 per-cell truth error", "q1_truth_error.R",
     "same spike-in design as TableS37; DecontX/SoupX/scCDC on identical 0/5/10/20% matrices; "
     "per-cell delta against each tool's own unspiked estimate; RMSLE/sMAPE/MedAE/Kendall/R2/CCC; "
     "TablesS76-S78"),
    ("Q1 main figure", "make_main_figure5_v14.py",
     "matplotlib 3.11.2; values read directly from TablesS74-S77; PNG/PDF/TIFF 300 dpi"),
    ("Double-anonymised format restructure", "v14_format_restructure.py",
     "moves declarations to Author Details; renumbers scientific report to journal section order"),
    ("Cross-checksums", "repro_pack.py / repro_pack2.py",
     "MD5 of 33 raw ZIPs + all nested scripts + manuscript + all supplementary tables"),
]


def build_registry() -> None:
    out = TAB / "TableS49_parameter_registry.csv"
    with out.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["analysis", "script", "key_parameters_and_versions"])
        for row in PARAMS:
            w.writerow(row)
    print(f"TableS49 written ({len(PARAMS)} analyses)")


def refresh_session_info() -> None:
    code = (
        "si <- sessionInfo(); "
        "lines <- capture.output(si); "
        "writeLines(lines, 'D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project/"
        "05_report/sessionInfo_refresh.txt'); "
        "cat('pkgs loaded:', length(si$loadedOnly) + length(si$otherPkgs), '\\n')"
    )
    subprocess.run([RSCRIPT, "-e", code], check=False)
    print("sessionInfo_refresh.txt written")


if __name__ == "__main__":
    build_checksums()
    build_registry()
    refresh_session_info()
