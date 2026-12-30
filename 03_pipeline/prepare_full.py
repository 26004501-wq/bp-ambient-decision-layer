import csv, zipfile, gzip
from pathlib import Path

ROOT = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project")
ZDIR = ROOT / "02_public_data/zenodo_hra005922"
DST = ROOT / "02_public_data/unzipped_full"
DST.mkdir(parents=True, exist_ok=True)
SHEET = ROOT / "03_pipeline/sample_sheet_full.csv"

def unzip_all(dst: Path):
    for zp in sorted(ZDIR.glob("*.zip")):
        target = dst / zp.stem
        if not (target / "matrix.mtx.gz").exists() and not list(target.rglob("matrix.mtx.gz")):
            try:
                with zipfile.ZipFile(zp) as zf:
                    zf.extractall(target)
                print("unzipped", zp.name)
            except Exception as e:
                print("UNZIP FAIL", zp.name, e)

def find_matrix_dir(target: Path):
    hits = list(target.rglob("matrix.mtx.gz"))
    if not hits:
        hits = list(target.rglob("matrix.mtx"))
    if not hits:
        hits = list(target.rglob("*.h5"))
    if not hits:
        return None
    return hits[0].parent

def count_cells(mdir: Path):
    bc = list(mdir.glob("barcodes.tsv.gz")) or list(mdir.glob("barcodes.tsv"))
    if bc:
        op = gzip.open if bc[0].suffix == ".gz" else open
        try:
            with op(bc[0], "rt", encoding="utf-8", errors="ignore") as fh:
                return sum(1 for _ in fh)
        except Exception:
            return 0
    return 0

unzip_all(DST)

rows = []
for zp in sorted(ZDIR.glob("*.zip")):
    stem = zp.stem                       # e.g. BP1_skin / BP7_PBMC / HC9_PBMC
    patient, comp = stem.rsplit("_", 1)
    group = "BP" if patient.startswith("BP") else "HC"
    target = DST / stem
    mdir = find_matrix_dir(target)
    if mdir is None:
        print("NO MATRIX for", stem)
        continue
    n = count_cells(mdir)
    rows.append({
        "sample_id": stem,
        "patient_id": patient,
        "group": group,
        "compartment": comp.lower(),
        "matrix_dir": str(mdir).replace("\\", "/"),
        "n_cells": n,
        "batch": "Zenodo_10924853",
    })

with open(SHEET, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)

print("samples:", len(rows))
import collections
byc = collections.Counter((r["group"], r["compartment"]) for r in rows)
print(dict(byc))
print("total cells (raw est):", sum(r["n_cells"] for r in rows))
