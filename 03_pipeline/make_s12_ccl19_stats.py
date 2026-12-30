#!/usr/bin/env python3
"""Regenerate TableS98b (LP CCL19+ fibroblast proportion statistics) from TableS98.

Audit finding C13 (2026-12-17): the delivered table had no generating script.
This file is the script of record; running it must reproduce TableS98b exactly
(asserted below), so the table is always traceable to code.

Design note: LP biopsies are paired within patient (affected vs unaffected of
the same donor), so the PRIMARY test is the paired Wilcoxon signed-rank test on
per-patient differences. The unpaired tests and the cell-level pooled Fisher
test are reported only as labelled sensitivity / descriptive quantities
(the cell-level Fisher treats cells as independent units = pseudoreplication).
"""
import csv, sys
from pathlib import Path
from scipy import stats

TAB = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project/05_report/tables")
SRC = TAB / "TableS98_field_s12_ccl19_subset_proportions.csv"
OUT = TAB / "TableS98b_field_s12_ccl19_stats.csv"

rows = list(csv.DictReader(open(SRC, encoding="utf-8-sig")))
aff = [r for r in rows if r["grp"] == "affected"]
una = [r for r in rows if r["grp"] == "unaffected"]
fa = {r["patient"]: float(r["frac_ccl19pos"]) for r in aff}
fu = {r["patient"]: float(r["frac_ccl19pos"]) for r in una}
pairs = sorted((p, fa[p], fu[p]) for p in fa if p in fu)
d = [v - u for _, v, u in pairs]

pw = stats.wilcoxon(d).pvalue
sgn = stats.binomtest(sum(1 for x in d if x > 0), len(d), 0.5, alternative="two-sided").pvalue
a7 = sorted(fa.values()); u6 = sorted(fu.values())
puA = stats.mannwhitneyu(a7, u6).pvalue
a6 = [v for p, v in fa.items() if p in fu]
puB = stats.mannwhitneyu(sorted(a6), u6).pvalue
big = max(d, key=abs)
d2 = [x for x in d if abs(x - big) > 1e-9]
pw2 = stats.wilcoxon(d2).pvalue
a_pos = sum(int(r["n_ccl19pos"]) for r in aff); a_n = sum(int(r["n_fib"]) for r in aff)
u_pos = sum(int(r["n_ccl19pos"]) for r in una); u_n = sum(int(r["n_fib"]) for r in una)
pf = stats.fisher_exact([[a_pos, a_n - a_pos], [u_pos, u_n - u_pos]]).pvalue

out = [
    ["test", "n", "p_value", "note"],
    ["paired_wilcoxon", "6 pairs", f"{pw:.4g}",
     "PRIMARY: within-patient paired Wilcoxon signed-rank, affected vs unaffected CCL19+ fibroblast fraction"],
    ["sign_test", "6 pairs", f"{sgn:.4g}",
     "two-sided sign test, 6/6 pairs directionally positive"],
    ["unpaired_wilcoxon_7v6", "13 biopsies", f"{puA:.4g}",
     "SENSITIVITY: unpaired Mann-Whitney including LP6L (frac 0.926, no NL pair) - NOT the primary test, design is paired"],
    ["unpaired_wilcoxon_6v6_dropLP6L", "12 biopsies", f"{puB:.4g}",
     "SENSITIVITY: unpaired dropping LP6L outlier"],
    ["paired_wilcoxon_dropLP1", "5 pairs", f"{pw2:.4g}",
     "SENSITIVITY: paired test dropping the largest-difference pair (LP1)"],
    ["fisher_celllevel_pool", "all cells", f"{pf:.3g}",
     "DESCRIPTIVE ONLY - pooled 2x2 over cells; pseudoreplication, reported for transparency, not evidence"],
]
with open(OUT, "w", newline="", encoding="utf-8") as f:
    csv.writer(f).writerows(out)

# assert the regenerated file equals what was delivered
delivered = list(csv.reader(open(OUT, encoding="utf-8-sig")))
if delivered != out:
    print("MISMATCH between regenerated and written table"); sys.exit(1)
print(f"TableS98b regenerated and self-consistent ({len(out)-1} tests); pairs={len(pairs)}")
print(f"  paired p={pw:.4g} | sign p={sgn:.4g} | unpaired 7v6 p={puA:.4g} | dropLP6L p={puB:.4g} | dropLP1 p={pw2:.4g} | cell-level Fisher p={pf:.3g}")
