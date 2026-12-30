import csv, glob, math, os, sys
from collections import Counter
from pathlib import Path

OUT = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project/04_results/vdj_mixcr")
TAB = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project/05_report/tables")
TAB.mkdir(parents=True, exist_ok=True)

def load_clones(path):
    by_sample = {}
    with open(path, encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            aa = r["aaSeqCDR3"].strip()
            if not aa:
                continue
            n = int(float(r["count"] or 0))
            s = by_sample.setdefault(r["sample"], Counter())
            s[aa] += n
    return by_sample

by_sample = load_clones(OUT / "all_clonotypes.tsv")
print("samples:", {k: len(v) for k, v in by_sample.items()})

def jaccard(a, b):
    return len(a & b) / len(a | b) if a | b else 0.0

def morisita_horn(ca, cb):
    Na, Nb = sum(ca.values()), sum(cb.values())
    if not Na or not Nb:
        return 0.0
    shared = set(ca) & set(cb)
    num = 2 * sum(ca[x] * cb[x] for x in shared)
    den = (sum((x / Na) ** 2 for x in ca.values()) * Na * Na +
           sum((x / Nb) ** 2 for x in cb.values()) * Nb * Nb)
    return num / den if den else 0.0

samples = sorted(by_sample)
rows = []
for i, s1 in enumerate(samples):
    for s2 in samples[i + 1:]:
        a, b = by_sample[s1], by_sample[s2]
        rows.append({"sample1": s1, "sample2": s2,
                     "n1": len(a), "n2": len(b),
                     "shared": len(a & b),
                     "jaccard": round(jaccard(set(a), set(b)), 4),
                     "morisita_horn": round(morisita_horn(a, b), 4)})
with open(TAB / "TableS22_clonal_sharing_pairs.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)

# focused comparisons: lesional skin vs active PBMC within patient, vs cross-patient/HC baseline
def pick(sample, token):
    hits = [s for s in samples if sample in s and token.lower() in s.lower()]
    return hits[0] if hits else None

focus = []
bp = ["BP1", "BP2"]
for p in bp:
    skin = pick(p, "L_TCR")
    blood = pick(p, "active_PBMC_TCR")
    if skin and blood:
        a, b = by_sample[skin], by_sample[blood]
        focus.append({"comparison": f"{p}-L vs {p}-activePBMC", "jaccard": round(jaccard(set(a), set(b)), 4),
                      "morisita_horn": round(morisita_horn(a, b), 4)})
# cross-patient baseline: BP1-L vs BP2-activePBMC etc.
cross = []
for p1, p2 in [("BP1", "BP2")]:
    s1, s2 = pick(p1, "L_TCR"), pick(p2, "active_PBMC_TCR")
    if s1 and s2:
        a, b = by_sample[s1], by_sample[s2]
        cross.append({"comparison": f"{p1}-L vs {p2}-activePBMC (cross-patient)",
                      "jaccard": round(jaccard(set(a), set(b)), 4),
                      "morisita_horn": round(morisita_horn(a, b), 4)})
# HC baseline: BP-L vs HC PBMC
hc = [s for s in samples if "HC" in s and "PBMC" in s]
base = []
for p in bp:
    skin = pick(p, "L_TCR")
    for h in hc:
        a, b = by_sample[skin], by_sample[h]
        base.append({"comparison": f"{p}-L vs {h}-PBMC (HC baseline)", "jaccard": round(jaccard(set(a), set(b)), 4),
                     "morisita_horn": round(morisita_horn(a, b), 4)})
allf = focus + cross + base
with open(TAB / "TableS23_clonal_sharing_focus.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=["comparison", "jaccard", "morisita_horn"])
    w.writeheader(); w.writerows(allf)
for r in allf:
    print(r)
print("clonal sharing analysis done")
