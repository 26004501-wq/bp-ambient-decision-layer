#!/usr/bin/env python3
"""Backfill TableS85 (master verdict table) from the current gate tables.

Why: the 2026-12-10 revision reran S08 (all 10 controls), S09S10 (cap fix) and
S07 (patient-level v2.1), but TableS85 was only partially hand-patched and a
verification error left the S09S10 rows stale (POSTN replication verdict
changed robust -> tool-specific). This script makes the master table derive
from the gate tables so the two can never drift again, and asserts equality.

Mapping (gene-level gates only; category gate TableS89 and the BP rows from the
main manuscript are left untouched and reported as skipped):
  Kim 2023 HS                  -> TableS88
  Kim 2023 HS - replication    -> TableS92
  S07 AD 2026                  -> TableS93 (+ contrast fixed by claim_id block)
  Kersh 2024 / lichen planus   -> TableS87
  Hughes 2020                  -> TableS91
"""
import csv, sys, re
from pathlib import Path

ROOT = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project")
TAB = ROOT / "05_report/tables"
MAIN = TAB / "TableS85_field_reanalysis_gene_verdicts.csv"

def load(p):
    with open(p, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))

def key_gene_ct(r):
    return (r["claimed_gene"].strip().upper(), r["our_celltype"].strip().lower())

gates = {
    "S88": load(TAB / "TableS88_field_s08_gse220116_gate.csv"),
    "S92": load(TAB / "TableS92_field_s09s10_hs_replication.csv"),
    "S87": load(TAB / "TableS87_field_s12_gse254542_gate.csv"),
    "S91": load(TAB / "TableS91_field_s06_gse150672_gate.csv"),
    "S93": load(TAB / "TableS93_field_s07_gse328048_gate.csv"),
}
gidx = {}
for name, rows in gates.items():
    for r in rows:
        if "contrast" in r:
            k = (r["claimed_gene"].strip().upper(), r["our_celltype"].strip().lower(),
                 r["contrast"].strip())
        else:
            k = (r["claimed_gene"].strip().upper(), r["our_celltype"].strip().lower())
        gidx[(name,) + k] = r

# S07 claim_id -> contrast (verified against the pre-revision table)
S07_CONTRAST = {}
for cid, ct, con in [("C43","keratinocyte","Les_vs_Control"),("C44","keratinocyte","Les_vs_Control"),
                     ("C45","keratinocyte","Les_vs_Control"),("C46","keratinocyte","Les_vs_Control"),
                     ("C47","keratinocyte","Les_vs_Nonles"),("C48","keratinocyte","Les_vs_Nonles"),
                     ("C49","keratinocyte","Les_vs_Nonles"),("C50","keratinocyte","Les_vs_Nonles"),
                     ("C51","fibroblast","Les_vs_Control"),("C52","fibroblast","Les_vs_Control"),
                     ("C53","fibroblast","Les_vs_Control"),("C54","fibroblast","Les_vs_Control"),
                     ("C55","fibroblast","Les_vs_Nonles"),("C56","fibroblast","Les_vs_Nonles"),
                     ("C57","fibroblast","Les_vs_Nonles"),("C58","fibroblast","Les_vs_Nonles")]:
    S07_CONTRAST[cid] = (ct, con)

def gate_for(row):
    src = row["source"]
    cid = row["claim_id"]
    ct = row["our_celltype"].strip().lower()
    g = row["claimed_gene"].strip().upper()
    if src.startswith("S07 AD 2026"):
        ct2, con = S07_CONTRAST[cid]
        return ("S93", g, ct2, con), gidx.get(("S93", g, ct2, con))
    if "replication" in src:
        return ("S92", g, ct), gidx.get(("S92", g, ct))
    if src.startswith("Kim 2023 HS"):
        return ("S88", g, ct), gidx.get(("S88", g, ct))
    if "Kersh" in src:
        return ("S87", g, ct), gidx.get(("S87", g, ct))
    if "Hughes" in src:
        return ("S91", g, ct), gidx.get(("S91", g, ct))
    return None, None

def dx_verdict_text(gr, raw_sig):
    if not raw_sig:
        return "not gateable" if not gr.get("decontx_padj") else "n/a"
    p = gr.get("decontx_padj", "").strip()
    if p == "":
        return "ABSENT from DecontX corrected universe"
    try:
        pv = float(p)
    except ValueError:
        return p
    return f"RETAINED (padj {pv:g})" if pv < 0.05 else f"lost significance (padj {pv:g})"

rows = load(MAIN)
cols = list(rows[0].keys())
changed, skipped, mismatch = [], [], []

for r in rows:
    k, gr = gate_for(r)
    if gr is None:
        skipped.append(r["claim_id"]); continue
    before = {c: r[c] for c in ("raw_lfc", "raw_padj", "raw_significant", "decontx_padj",
                               "soupx_padj", "CCS", "gate_class")}
    raw_sig = gr["raw_significant"].strip().upper() == "TRUE"
    special = ""
    gc_old = r["gate_class"].lower()
    if "inverse" in gc_old or "out-of-claim" in gc_old:
        special = " (inverse direction, out-of-claim)" if "inverse" in gc_old else " (out-of-claim observation)"
    # preserve provenance suffixes so the verdict class stays countable while the
    # provenance (replication arm / incidental observation) is not lost
    suffix = ""
    for tag in ["(replication)", "(incidental)"]:
        if tag in r["gate_class"]:
            suffix = " " + tag
    new_gc = gr["gate_class"].strip()
    if new_gc == "robust" and special:
        new_gc = "robust" + special
    elif suffix:
        new_gc = new_gc + suffix
    r["raw_lfc"] = gr["raw_lfc"].strip()
    r["raw_padj"] = gr["raw_padj"].strip()
    r["raw_significant"] = "True" if raw_sig else "False"
    r["decontx_padj"] = gr.get("decontx_padj", "").strip()
    r["soupx_padj"] = gr.get("soupx_padj", "").strip()
    r["CCS"] = gr.get("CCS", "").strip()
    r["gate_class"] = new_gc
    r["decontx_verdict"] = dx_verdict_text(gr, raw_sig)
    # stale-string hygiene across every field
    for c in cols:
        v = r[c]
        v = v.replace("42 patients", "72 subjects (52 AD patients)")
        v = v.replace("14,385 cells", "26,117 cells").replace("14,385", "26,117")
        v = v.replace("64,289", "43,316")
        # audit v4: the free-text note for C38 (POSTN replication) still said
        # "flips to robust" after the cap fix flipped the verdict to
        # tool-specific (CCS 0.5). Structured columns were synced from the gate
        # table but the note was not; keep the prose consistent with the verdict.
        if c == "note" and r["claim_id"] == "C38":
            v = v.replace(
                "POSTN flips to robust in the replication arm (S08: not-reproducible at step 0)",
                "POSTN is corrector-dependent (tool-specific, CCS 0.5) in the replication arm "
                "(S08: not-reproducible at step 0)")
        r[c] = v
    after = {c: r[c] for c in before}
    if before != after:
        changed.append((r["claim_id"], r["claimed_gene"], r["our_celltype"], before, after))

# assertion pass: TableS85 must now equal the gates
for r in rows:
    k, gr = gate_for(r)
    if gr is None:
        continue
    for f85, fg in [("raw_lfc", "raw_lfc"), ("raw_padj", "raw_padj"),
                    ("decontx_padj", "decontx_padj"), ("soupx_padj", "soupx_padj"), ("CCS", "CCS")]:
        a, b = r[f85].strip(), gr.get(fg, "").strip()
        if a != b:
            mismatch.append((r["claim_id"], f85, a, b))
    if r["raw_significant"] != ("True" if gr["raw_significant"].strip().upper() == "TRUE" else "False"):
        mismatch.append((r["claim_id"], "raw_significant", r["raw_significant"], gr["raw_significant"]))
    # audit v4: prose note must not contradict the synced verdict
    if r["claim_id"] == "C38" and "flips to robust" in r.get("note", ""):
        mismatch.append((r["claim_id"], "note", "contains stale 'flips to robust'", "tool-specific"))

with open(MAIN, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=cols); w.writeheader(); w.writerows(rows)

print(f"rows={len(rows)} backfilled_from_gates={len(rows)-len(skipped)} skipped={len(skipped)}")
print("skipped (category/BP rows, untouched):", ",".join(skipped))
print(f"changed rows: {len(changed)}")
for cid, gene, ct, b, a in changed:
    diffs = [f"{k}: {b[k]!r} -> {a[k]!r}" for k in b if b[k] != a[k]]
    print(f"  {cid} {gene} ({ct}): " + "; ".join(diffs))
print(f"ASSERTION mismatches vs gates: {len(mismatch)}")
for m in mismatch[:20]:
    print("  MISMATCH", m)
sys.exit(1 if mismatch else 0)
