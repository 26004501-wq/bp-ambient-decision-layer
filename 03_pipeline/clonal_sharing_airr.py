import csv, glob, os, math
from collections import Counter
from pathlib import Path

OUT = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project/04_results/igblast")
TAB = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project/05_report/tables")
TAB.mkdir(parents=True, exist_ok=True)

SAMPLE_LABEL = {
    "BP2_L_TCR__SRR29430488_2": "BP2_L_skin",
    "BP2_active_PBMC_TCR__SRR29430484_2": "BP2_active_PBMC",
    "BP1_L_TCR__SRR29430489_2": "BP1_L_skin",
    "BP1_active_PBMC_TCR__SRR29430485_2": "BP1_active_PBMC",
    "HC1_PBMC_TCR__SRR29430480_2": "HC1_PBMC",
    "HC2_PBMC_TCR__SRR29430479_2": "HC2_PBMC",
}

def load_airr(path):
    """productive clonotypes: unique aaSeqCDR3 counted by read frequency (approx: 1 read per AIRR row)."""
    cnt = Counter()
    total = 0
    with open(path, encoding="utf-8") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        for r in rd:
            total += 1
            aa = (r.get("cdr3_aa") or "").strip()
            prod = (r.get("productive") or "").lower()
            vcall = r.get("v_call", "")
            if not aa or aa in ("None", ""):
                continue
            if prod not in ("t", "true", "true_revcomp"):
                continue
            if not str(vcall).startswith("TR"):
                continue
            cnt[aa] += 1
    return cnt, total

by_sample = {}
read_totals = {}
# Prefer the pre-filtered AIRR tables (productive CDR3 only); fall back to raw IgBlast output.
files = sorted(OUT.glob("*.airr.filtered.tsv"))
if not files:
    files = sorted(OUT.glob("*.airr.tsv"))
for p in files:
    tag = p.name.split(".airr")[0]
    sample = SAMPLE_LABEL.get(tag, tag)
    cnt, total = load_airr(p)
    if total == 0:
        continue
    by_sample[sample] = cnt
    read_totals[sample] = {"reads_in_file": total, "productive_clonotypes": sum(cnt.values()),
                           "unique_cdr3": len(cnt)}
    print(sample, "reads:", total, "productive reads:", sum(cnt.values()), "unique CDR3:", len(cnt))

with open(TAB / "TableS22_igblast_clonotype_summary.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["sample", "reads_in_file", "productive_reads", "unique_cdr3"])
    for s, d in read_totals.items():
        w.writerow([s, d["reads_in_file"], d["productive_clonotypes"], d["unique_cdr3"]])

def jaccard(a, b):
    return len(a & b) / len(a | b) if a | b else 0.0

def morisita(ca, cb):
    Na, Nb = sum(ca.values()), sum(cb.values())
    if not Na or not Nb:
        return 0.0
    shared = set(ca) & set(cb)
    num = 2 * sum(ca[x] * cb[x] for x in shared)
    den = (sum((x / Na) ** 2 for x in ca.values()) * Na * Na +
           sum((x / Nb) ** 2 for x in cb.values()) * Nb * Nb)
    return num / den if den else 0.0

samples = sorted(by_sample)
pairs = []
for i, s1 in enumerate(samples):
    for s2 in samples[i + 1:]:
        a, b = by_sample[s1], by_sample[s2]
        pairs.append({"sample1": s1, "sample2": s2, "n1": len(a), "n2": len(b),
                      "shared": len(set(a) & set(b)),
                      "jaccard": round(jaccard(set(a), set(b)), 4),
                      "morisita_horn": round(morisita(a, b), 4)})
if pairs:
    with open(TAB / "TableS23_clonal_sharing_pairs.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(pairs[0].keys()))
        w.writeheader(); w.writerows(pairs)

# focused: within-patient skin-vs-blood, cross-patient, HC baseline
focus = []
for p in ["BP1", "BP2"]:
    skin = next((s for s in samples if s.startswith(p) and "L_skin" in s), None)
    blood = next((s for s in samples if s.startswith(p) and "active_PBMC" in s), None)
    if skin and blood:
        a, b = by_sample[skin], by_sample[blood]
        focus.append({"comparison": f"{p} lesional skin vs {p} active PBMC",
                      "shared_cdr3": len(set(a) & set(b)),
                      "jaccard": round(jaccard(set(a), set(b)), 4),
                      "morisita_horn": round(morisita(a, b), 4)})
for p1, p2 in [("BP1", "BP2"), ("BP2", "BP1")]:
    skin = next((s for s in samples if s.startswith(p1) and "L_skin" in s), None)
    blood = next((s for s in samples if s.startswith(p2) and "active_PBMC" in s), None)
    if skin and blood:
        a, b = by_sample[skin], by_sample[blood]
        focus.append({"comparison": f"cross-patient {p1} skin vs {p2} PBMC",
                      "shared_cdr3": len(set(a) & set(b)),
                      "jaccard": round(jaccard(set(a), set(b)), 4),
                      "morisita_horn": round(morisita(a, b), 4)})
hcs = [s for s in samples if s.startswith("HC")]
for p in ["BP1", "BP2"]:
    skin = next((s for s in samples if s.startswith(p) and "L_skin" in s), None)
    for h in hcs:
        if not skin or skin not in by_sample or h not in by_sample:
            continue
        a, b = by_sample[skin], by_sample[h]
        focus.append({"comparison": f"{p} skin vs {h} PBMC (HC baseline)",
                      "shared_cdr3": len(set(a) & set(b)),
                      "jaccard": round(jaccard(set(a), set(b)), 4),
                      "morisita_horn": round(morisita(a, b), 4)})
if focus:
    with open(TAB / "TableS24_clonal_sharing_focus.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(focus[0].keys()))
        w.writeheader(); w.writerows(focus)
    print("\n=== focused comparisons ===")
    for r in focus:
        print(r)
print("\nclonal sharing done")
