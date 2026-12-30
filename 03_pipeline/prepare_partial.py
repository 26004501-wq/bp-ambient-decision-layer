#!/usr/bin/env python3
"""Build a sample sheet from currently complete Zenodo zips (early pilot)."""
from __future__ import annotations

import csv
import json
import re
import urllib.request
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "02_public_data" / "zenodo_hra005922"
DST = ROOT / "02_public_data" / "unzipped"


def main() -> None:
    req = urllib.request.Request("https://zenodo.org/api/records/10924853",
                                 headers={"User-Agent": "BP-scRNA-partial/1.0"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        meta = json.load(resp)
    expected = {f["key"]: f["size"] for f in meta["files"]}
    rows = []
    for zp in sorted(SRC.glob("*.zip")):
        if not zp.exists() or zp.stat().st_size != expected.get(zp.name):
            continue
        stem = zp.stem
        target = DST / stem
        mdir = next((p.parent for p in target.rglob("matrix.mtx.gz")), None)
        if mdir is None:
            with zipfile.ZipFile(zp) as zf:
                zf.extractall(target)
            mdir = next((p.parent for p in target.rglob("matrix.mtx.gz")), None)
        if mdir is None:
            continue
        n_cells = 0
        bc = mdir / "barcodes.tsv.gz"
        if bc.exists():
            import gzip
            with gzip.open(bc, "rt", encoding="utf-8", errors="ignore") as fh:
                n_cells = sum(1 for _ in fh)
        m = re.match(r"^(BP|HC)(\d+)_(skin|PBMC|blister)$", stem)
        if not m:
            continue
        group, num, comp = m.groups()
        rows.append({
            "sample_id": stem, "patient_id": f"{group}{num}", "group": group,
            "compartment": comp.lower(), "timepoint": "baseline",
            "treatment": "untreated" if group == "BP" else "none", "response": "NA",
            "batch": "Zenodo_10924853", "bpdai": "NA", "anti_bp180": "NA",
            "anti_bp230": "NA", "eos_count": "NA",
            "matrix_dir": str(mdir).replace("\\", "/"), "n_cells": n_cells,
        })
    out = ROOT / "03_pipeline" / "sample_sheet_partial.csv"
    with out.open("w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    print(f"Complete samples: {len(rows)}; cells: {sum(r['n_cells'] for r in rows)} -> {out}")


if __name__ == "__main__":
    main()
