"""P0-5: reproducibility package for the 33-sample public BP cohort.

Generates:
  - TableS13_file_checksums.csv      (33 raw ZIPs + key scripts/tables; pilot version backed up)
  - sample_sheet_full_relative.csv   (relative paths only)
  - TableS32_datasheet.csv           (Datasheets-for-Datasets style metadata)
No original data are modified.
"""
from __future__ import annotations
import csv
import hashlib
from pathlib import Path

ROOT = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project")
ZIP_DIR = ROOT / "02_public_data" / "zenodo_hra005922"
TAB = ROOT / "05_report" / "tables"
PIPE = ROOT / "03_pipeline"


def md5(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def rel(p: Path) -> str:
    return p.relative_to(ROOT).as_posix()


def main() -> None:
    TAB.mkdir(parents=True, exist_ok=True)

    # Back up the obsolete 13-sample checksum table once.
    old = TAB / "TableS13_file_checksums.csv"
    backup = TAB / "TableS13_pilot13_checksums.csv"
    if old.exists() and not backup.exists():
        old.replace(backup)

    zips = sorted(ZIP_DIR.glob("*.zip"))
    if len(zips) != 33:
        raise RuntimeError(f"Expected 33 raw ZIPs, found {len(zips)}")

    rows = []
    for z in zips:
        rows.append({"file": rel(z), "size_bytes": z.stat().st_size, "md5": md5(z)})
        print("checksum", z.name, flush=True)

    key_files = [
        PIPE / "run_pipeline.R", PIPE / "doublet_decontx.R", PIPE / "qc2_full.R",
        PIPE / "sample_sheet_full.csv", ROOT / "05_report" / "methods_manuscript.md",
    ] + sorted(TAB.glob("TableS2[5-9]*.csv")) + sorted(TAB.glob("TableS3[0-2]*.csv"))
    for p in key_files:
        if p.exists():
            rows.append({"file": rel(p), "size_bytes": p.stat().st_size, "md5": md5(p)})

    with old.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["file", "size_bytes", "md5"])
        w.writeheader()
        w.writerows(rows)

    # Relative-path sample sheet.
    src = PIPE / "sample_sheet_full.csv"
    with src.open(encoding="utf-8") as fh:
        sheet = list(csv.DictReader(fh))
    for r in sheet:
        r["matrix_dir"] = Path(r["matrix_dir"]).relative_to(ROOT).as_posix()
    dst = PIPE / "sample_sheet_full_relative.csv"
    with dst.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(sheet[0].keys()))
        w.writeheader()
        w.writerows(sheet)

    # Datasheet (condensed, based on Datasheets for Datasets, Gebru et al. 2021).
    from collections import Counter
    grp = Counter((r["group"], r["compartment"]) for r in sheet)
    datasheet = [
        ("Dataset name", "Zenodo record 10924853 / Nat Commun 15:5949 (2024)"),
        ("DOI", "10.5281/zenodo.10924853"),
        ("License", "CC BY 4.0"),
        ("Motivation", "Original purpose: immune-stromal crosstalk in bullous pemphigoid; "
                       "current reuse: reproducible ambient-RNA correction benchmark"),
        ("Composition", "; ".join(f"{g}-{c}={n}" for (g, c), n in sorted(grp.items()))),
        ("Total samples", str(len(sheet))),
        ("Cell material", "10x Genomics scRNA-seq; filtered count matrices only (no empty droplets)"),
        ("Collection process", "See original publication; no new human material collected here"),
        ("Preprocessing / cleaning", "Cell Ranger filtered matrices as deposited; QC and "
                                     "downsampling to <=3000 cells/sample in run_pipeline.R"),
        ("Uses", "Methodological benchmarking of doublet/ambient correction and DE stability"),
        ("Distribution", "Zenodo open access; analysis outputs in 05_report/tables/"),
        ("Maintenance", "Static archival dataset; no updates expected"),
        ("Ethics", "No new ethics review: fully public, de-identified secondary analysis"),
        ("Known limitations", "No raw matrix with empty droplets; no clinical variables; "
                              "BP skin and BP blister samples are from different patients; "
                              "healthy skin and healthy PBMC donors do not overlap"),
    ]
    with (TAB / "TableS32_datasheet.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["field", "value"])
        w.writerows(datasheet)
    print("DONE: 33 checksums, relative sample sheet, datasheet", flush=True)


if __name__ == "__main__":
    main()
