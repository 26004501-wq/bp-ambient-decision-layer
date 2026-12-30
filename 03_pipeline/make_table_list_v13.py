#!/usr/bin/env python3
"""Generate the curated supplementary-table index for the v13 submission."""
from __future__ import annotations

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TAB = ROOT / "05_report" / "tables"
OUT = ROOT / "submissions" / "JIDInnovations" / "06_TableList.md"

SUBMITTED = {
    13, 15, 28, 29, 30, 32, 33, 34, 35, 36, 37, 38, 39, 49, 51, 52, 53,
    54, 55, 56, 57, 58, 59, 60, 61, 63, 64, 65, 66, 67, 68, 69, 70, 71,
    72, 73, 74, 75, 76, 77, 78,
}

DESC = {
    13: "MD5 checksums of raw inputs, nested scripts, manuscript and tables",
    15: "Per-sample doublet calls (discovery subset)",
    28: "Full-cohort raw pseudobulk DE",
    29: "Full-cohort DecontX-corrected pseudobulk DE",
    30: "Full-cohort DE stability metrics",
    32: "Dataset datasheet",
    33: "Sample-level bootstrap confidence intervals",
    34: "Sample-label permutation test",
    35: "Leave-one-sample-out stability",
    36: "Spike-in design and target counts",
    37: "Spike-in removal and calibration truth metrics",
    38: "Spike-in DE false-positive counts",
    39: "Keratin / immune / housekeeping control panels",
    49: "Analysis parameter and version registry (28 entries)",
    51: "kNN batch-mixing metrics",
    52: "Random-seed sensitivity (42/123/777)",
    53: "Pseudobulk PCA and PERMANOVA",
    54: "Two-corrector (DecontX vs SoupX) comparison",
    55: "MSigDB Hallmark and C3 pathway/TF activity stability",
    56: "MSigDB C3 TF-target activity stability",
    57: "UCell signature-scoring sensitivity",
    58: "Atopic-dermatitis keratin-panel proxy audit",
    59: "Cross-disease rank consistency",
    60: "CCS verdict counts by cohort and cell type",
    61: "Gene-level CCS values",
    63: "CCS versus raw effect size",
    64: "CCS cell-type permutation tests (B = 10,000)",
    65: "FinnGen R11 cis-lookup for six CCS key genes",
    66: "SoupX matched-contamination sensitivity (rho 0.01/0.05/0.07)",
    67: "Count integrity and panel retention",
    68: "Centroid-based cell-identity agreement",
    69: "Marker log2FC and top-50 rank stability",
    70: "Gene-bootstrap 95% intervals for mean CCS",
    71: "Corrector-consistency gate sensitivity / false erasure",
    72: "Third-corrector (scCDC) DE stability",
    73: "Per-sample scCDC contamination-causing genes",
    74: "Q1 structural metrics (silhouette, purity, k-NN overlap)",
    75: "Cross-lineage marker specificity before/after correction",
    76: "Three-tool per-cell spike-in truth error (RMSLE/sMAPE/MedAE/tau/R2/CCC)",
    77: "Three-tool truth-panel recovery and housekeeping retention",
    78: "Runtime of DecontX, SoupX and scCDC in the truth benchmark",
}


def describe(path: Path) -> str:
    m = re.match(r"TableS(\d+)", path.name)
    num = int(m.group(1)) if m else -1
    if num in DESC and not any(k in path.name for k in ("previous", "pilot13")):
        base = DESC[num]
        if "61b" in path.name:
            return base + " - key-gene extract"
        if "63b" in path.name:
            return base + " - LFC test detail"
        if "summary" in path.name:
            return base + " - summary"
        return base
    stem = path.stem.replace("TableS", "Table S").replace("_", " ")
    if "previous" in path.name or "pilot13" in path.name:
        return "Superseded checksum/snapshot retained for audit only"
    return f"Repository audit file: {stem}"


files = sorted(TAB.glob("TableS*.csv"))
submit = [p for p in files if (int(re.match(r"TableS(\d+)", p.name).group(1)) in SUBMITTED
                               and "previous" not in p.name
                               and "pilot13" not in p.name)]
audit = [p for p in files if p not in submit]

lines = [
    "# Supplementary tables index",
    "",
    f"**Submitted tables: {len(submit)} files.** **Repository audit files (not uploaded): {len(audit)} files.**",
    "",
    "Numbering is inherited from earlier project stages and retains gaps at S1, S31, S50 and S62; "
    "v14 adds S74-S78 for the Q1-aligned truth/structure benchmark. "
    "the S62 results are merged into TableS60/S61. Files below are split into the journal submission set "
    "(cited in the manuscript or serving as checksum/registry/datasheet) and repository audit files "
    "(exploratory, superseded or duplicated exports).",
    "",
    "## Submitted supplementary tables",
    "",
    "| File | Description |",
    "|---|---|",
]
for p in submit:
    lines.append(f"| `{p.name}` | {describe(p)} |")
lines += ["", "## Repository audit files - not part of the submission", "",
          "| File | Description |", "|---|---|"]
for p in audit:
    lines.append(f"| `{p.name}` | {describe(p)} |")
OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")
print(f"wrote {OUT.name}: {len(submit)} submitted, {len(audit)} audit files")
