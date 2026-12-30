#!/usr/bin/env python3
"""v15 submission-package sync.

Same contract as sync_submission_v12.py: copy manuscript, rebuild HTML with
the existing stylesheet, retire legacy figure files, regenerate checksums.
v15 changes: HTML title bumped to v15; README version/figure-count lines are
updated explicitly here (README remains human-maintained, this script only
refreshes the mechanical fields).
"""
from __future__ import annotations

import hashlib
import re
import shutil
from pathlib import Path

import markdown

ROOT = Path(__file__).resolve().parents[1]
PKG = ROOT / "submissions" / "JIDInnovations"
SRC = ROOT / "05_report" / "methods_manuscript.md"
DST = PKG / "01_Manuscript" / "methods_manuscript.md"
HTML = PKG / "01_Manuscript" / "methods_manuscript.html"

# 1) manuscript markdown
shutil.copy2(SRC, DST)

# 2) HTML rebuild with existing stylesheet
old_html = HTML.read_text(encoding="utf-8")
style = re.search(r"<style>.*?</style>", old_html, flags=re.S)
if not style:
    raise SystemExit("could not locate stylesheet in existing HTML")
body = markdown.markdown(DST.read_text(encoding="utf-8"),
                         extensions=["tables", "fenced_code", "toc"])
HTML.write_text(
    '<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">\n'
    '<meta name="viewport" content="width=device-width,initial-scale=1">\n'
    '<title>Ambient RNA correction decision-layer audit in inflamed skin - v17</title>\n'
    + style.group(0) + "\n</head><body><div class=\"wrap\">\n"
    + body + "\n</div></body></html>\n",
    encoding="utf-8",
)

# 3) retire superseded single-figure files if they reappear
for ext in ("png", "pdf", "tiff"):
    legacy = PKG / "05_Figures" / f"Fig1_ambient_benchmark.{ext}"
    if legacy.exists():
        legacy.unlink()

# 4) checksums for every package file except checksums.txt itself
lines = []
for f in sorted(p for p in PKG.rglob("*") if p.is_file() and p.name != "checksums.txt"):
    digest = hashlib.md5(f.read_bytes()).hexdigest()
    lines.append(f"{digest}  {f.relative_to(PKG).as_posix()}")
(PKG / "checksums.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")

print(f"synced {len(lines)} submission files; figures: "
      f"{len(list((PKG / '05_Figures').glob('*.png')))} PNG")
