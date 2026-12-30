#!/usr/bin/env python3
"""Unpack Zenodo 10x zips, build a sample sheet, and inventory cell numbers."""
from __future__ import annotations

import csv
import json
import re
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "02_public_data" / "zenodo_hra005922"
DST = ROOT / "02_public_data" / "unzipped"
OUT = ROOT / "03_pipeline"


def find_matrix_dir(folder: Path) -> Path | None:
    for p in folder.rglob("matrix.mtx*"):
        return p.parent
    return None


def main() -> None:
    DST.mkdir(parents=True, exist_ok=True)
    rows = []
    for zp in sorted(SRC.glob("*.zip")):
        stem = zp.stem
        target = DST / stem
        mdir = find_matrix_dir(target)
        if mdir is None:
            with zipfile.ZipFile(zp) as zf:
                zf.extractall(target)
            mdir = find_matrix_dir(target)
        if mdir is None:
            print(f"WARN: no matrix found in {stem}")
            continue
        barcode = next((p for p in mdir.glob("barcodes.tsv*")), None)
        n_cells = 0
        if barcode:
            with barcode.open("r", encoding="utf-8", errors="ignore") as fh:
                n_cells = sum(1 for _ in fh)
        m = re.match(r"^(BP|HC)(\d+)_(skin|PBMC|blister)$", stem)
        if not m:
            print(f"WARN: unexpected sample name {stem}")
            continue
        group, num, compartment = m.groups()
        rows.append({
            "sample_id": stem,
            "patient_id": f"{group}{num}",
            "group": group,
            "compartment": compartment.lower(),
            "timepoint": "baseline",
            "treatment": "untreated" if group == "BP" else "none",
            "response": "NA",
            "batch": "Zenodo_10924853",
            "bpdai": "NA", "anti_bp180": "NA", "anti_bp230": "NA", "eos_count": "NA",
            "matrix_dir": str(mdir).replace("\\", "/"),
            "n_cells": n_cells,
        })
        print(f"{stem:<16} cells={n_cells:<6} matrix={mdir}")

    cols = list(rows[0].keys())
    with (OUT / "sample_sheet_public.csv").open("w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
    (OUT / "sample_inventory.json").write_text(
        json.dumps({"source": "Zenodo record 10924853 (Nat Commun 2024, PMID 39009587)",
                    "samples": rows}, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"\nWrote sample sheet: {len(rows)} samples, total cells={sum(r['n_cells'] for r in rows)}")


if __name__ == "__main__":
    main()
