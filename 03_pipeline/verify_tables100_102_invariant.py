#!/usr/bin/env python3
"""Independent TableS100 -> TableS102 invariant check.

After the 2026-12-17 precision fix, network_activity.R writes TableS100 and
immediately re-reads the deposited bytes before computing TableS102. This
script re-derives every pairwise Spearman rho and the significance counts
directly from the deposited TableS100 using only the Python standard library,
then compares them with the deposited TableS102. A non-zero mismatch means the
write/read invariant has been broken again (the old failure was 4/360 pairs,
max |delta rho| = 0.002881, caused by 15-significant-digit fwrite output).
"""
from __future__ import annotations

import csv
import math
from collections import defaultdict
from pathlib import Path

ROOT = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project")
TAB = ROOT / "05_report/tables"


def load(name: str):
    with open(TAB / name, encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


def average_ranks(values):
    order = sorted(range(len(values)), key=lambda i: values[i])
    out = [0.0] * len(values)
    i = 0
    while i < len(values):
        j = i
        while j + 1 < len(values) and values[order[j + 1]] == values[order[i]]:
            j += 1
        avg_rank = (i + j) / 2 + 1
        for k in range(i, j + 1):
            out[order[k]] = avg_rank
        i = j + 1
    return out


def spearman(x, y):
    rx, ry = average_ranks(x), average_ranks(y)
    n = len(x)
    mx, my = sum(rx) / n, sum(ry) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    sxx = sum((a - mx) ** 2 for a in rx)
    syy = sum((b - my) ** 2 for b in ry)
    return sxy / math.sqrt(sxx * syy) if sxx > 0 and syy > 0 else float("nan")


def main() -> int:
    s100 = load("TableS100_network_activity_differential.csv")
    s102 = load("TableS102_network_algorithm_concordance.csv")

    # (disease, lineage, corrector, resource) -> method -> source -> (score, padj)
    grouped = defaultdict(lambda: defaultdict(dict))
    for r in s100:
        key = (r["disease"], r["lineage"], r["corrector"], r["resource"])
        grouped[key][r["method"]][r["source"]] = (
            float(r["score"]),
            None if r["padj"] in ("", "NA") else float(r["padj"]),
        )

    recomputed = {}
    for key, by_method in grouped.items():
        methods = sorted(by_method)
        for i, a in enumerate(methods):
            for b in methods[i + 1:]:
                shared = sorted(s for s in (set(by_method[a]) & set(by_method[b]))
                                if by_method[a][s][0] is not None
                                and by_method[b][s][0] is not None)
                if len(shared) < 10:  # R side: complete.cases + sum(ok) >= 10
                    continue
                xa = [by_method[a][s][0] for s in shared]
                xb = [by_method[b][s][0] for s in shared]
                rho = spearman(xa, xb)
                # R computes significant-source sets over the whole arm, not
                # just the complete-case intersection.
                sig_a = {s for s, v in by_method[a].items()
                         if v[1] is not None and v[1] < 0.05}
                sig_b = {s for s, v in by_method[b].items()
                         if v[1] is not None and v[1] < 0.05}
                union = sig_a | sig_b
                jac = round(len(sig_a & sig_b) / len(union), 4) if union else None
                recomputed[(key, a, b)] = (
                    round(rho, 4), len(shared), jac, len(sig_a), len(sig_b)
                )

    mism = []
    for r in s102:
        key = (r["disease"], r["lineage"], r["corrector"], r["resource"])
        pair = (key, r["method_a"], r["method_b"])
        if pair not in recomputed:
            mism.append((pair, "missing from recomputation", ""))
            continue
        rho, n, jac, nsa, nsb = recomputed[pair]
        got = (float(r["spearman_rho"]), int(r["n_sources"]),
               float(r["jaccard_significant"]) if r["jaccard_significant"] else None,
               int(r["n_sig_a"]), int(r["n_sig_b"]))
        exp = (rho, n, jac, nsa, nsb)
        if any((a is None) != (b is None)
               or (a is not None and abs(a - b) > 1e-9)
               for a, b in zip(got, exp)):
            mism.append((pair, exp, got))

    print(f"TableS100 rows: {len(s100)} | TableS102 pairs: {len(s102)} | "
          f"recomputed pairs: {len(recomputed)}")
    print(f"mismatches: {len(mism)}")
    for pair, exp, got in mism[:10]:
        print("  MISMATCH", pair, "expected", exp, "deposited", got)
    if not mism:
        print("PASS: TableS102 is exactly recomputable from the deposited TableS100 bytes")
    return 1 if mism else 0


if __name__ == "__main__":
    raise SystemExit(main())
