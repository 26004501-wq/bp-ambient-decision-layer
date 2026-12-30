#!/usr/bin/env python3
"""Cross-database PPI recheck: STRING physical v12.5 vs the OmniPath result.

Same statistical design as TableS106 (network_lr_ppi.R) -- first-neighbour
fraction in a 20-gene myeloid marker set against a degree-matched random-node
null (2,000 permutations, Benjamini-Hochberg across the 8 tests), plus a
hypergeometric exact test that does not depend on the permutation pool -- applied
to an INDEPENDENT interaction graph (full physical links and a high-confidence
score>=700 subset). Agreement between the graphs would make the "network
evidence is gene-specific" conclusion database-robust; disagreement is reported
as such. Source: STRING v12.5 (Szklarczyk et al., DOI 10.1093/nar/gkae1113),
downloaded 2026-12-17.
"""
from __future__ import annotations

import csv
import gzip
import math
import random
from collections import defaultdict
from pathlib import Path

ROOT = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project")
RES = ROOT / "02_public_data/novelty_resources"
TAB = ROOT / "05_report/tables"

MYELOID = ["LYZ", "S100A8", "S100A9", "CD14", "CD68", "ITGAM", "FCGR3A",
           "CSF1R", "AIF1", "TYROBP", "LST1", "FCN1", "VCAN", "MNDA",
           "CFP", "CTSS", "CYBA", "NCF2", "CD163", "MS4A7"]
TEST = ["LYZ", "S100A8", "S100A9", "CXCL9", "CXCL10", "CCL19", "APOD", "TNFSF12"]
SEED = 42
N_PERM = 2000


def benjamini_hochberg(pvals):
    n = len(pvals)
    order = sorted(range(n), key=lambda i: pvals[i])
    out = [0.0] * n
    prev = 1.0
    for rank, i in enumerate(reversed(order), 1):
        k = n - rank + 1
        prev = min(prev, pvals[i] * n / k)
        out[i] = prev
    return out


def _logchoose(n, k):
    if k < 0 or k > n:
        return float("-inf")
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def hypergeom_sf(x, n_pop, k_success, k_draws):
    """P(X >= x) for X ~ Hypergeometric(pop=n_pop, successes=k_success, draws=k_draws)."""
    if x <= 0:
        return 1.0
    upper = min(k_success, k_draws)
    if x > upper:
        return 0.0
    s = 0.0
    for i in range(x, upper + 1):
        s += math.exp(_logchoose(k_success, i)
                      + _logchoose(n_pop - k_success, k_draws - i)
                      - _logchoose(n_pop, k_draws))
    return min(1.0, s)


def main():
    # symbol -> STRING id
    sym2id = {}
    with gzip.open(RES / "string_info_v12.5.txt.gz", "rt", encoding="utf-8") as fh:
        next(fh)
        for line in fh:
            pid, name = line.split("\t")[:2]
            sym2id[name] = pid

    adj_full: dict = defaultdict(set)   # all physical links (score >= 150)
    adj_high: dict = defaultdict(set)   # high-confidence subset (>= 700)
    n_full = n_high = 0
    with gzip.open(RES / "string_physical_v12.5.txt.gz", "rt", encoding="utf-8") as fh:
        fh.readline()
        for line in fh:
            p1, p2, sc = line.split()
            s = int(sc)
            if s >= 150:
                adj_full[p1].add(p2)
                adj_full[p2].add(p1)
                n_full += 1
                if s >= 700:
                    adj_high[p1].add(p2)
                    adj_high[p2].add(p1)
                    n_high += 1
    print(f"full physical: {len(adj_full)} nodes / {n_full // 2} edges | "
          f"score>=700: {len(adj_high)} nodes / {n_high // 2} edges")

    rows = []
    for label, graph in (("full_physical", adj_full), ("score_ge_700", adj_high)):
        myel_in = [sym2id[m] for m in MYELOID
                   if m in sym2id and graph.get(sym2id[m])]
        myel_set = set(myel_in)
        n_pop = len(graph)
        k_success = sum(1 for m in myel_in if m in graph)
        for g in TEST:
            gid = sym2id.get(g)
            nb = graph.get(gid, set())
            k = len(nb)
            if k == 0:
                rows.append({"graph": label, "gene": g, "degree": 0,
                             "observed_myeloid_n": 0, "observed_myeloid_frac": 0.0,
                             "hyper_p": 1.0, "null_mean_frac": None,
                             "fold_enrichment": None, "p_empirical": 1.0,
                             "p_bh_hyper": None, "p_bh_perm": None})
                continue
            obs_n = len(nb & myel_set)
            obs = obs_n / k
            hyper_p = hypergeom_sf(obs_n, n_pop, k_success, k)
            pool = [n for n, nbs in graph.items() if len(nbs) == k]
            rng = random.Random(SEED)
            cnt_ge = 0
            null_sum = 0.0
            for _ in range(N_PERM):
                dn = pool[rng.randrange(len(pool))] if pool else None
                dnb = graph.get(dn, set()) if dn else set()
                fr = (len(dnb & myel_set) / len(dnb)) if dnb else 0.0
                null_sum += fr
                if (obs > 0 and fr >= obs) or obs == 0:
                    cnt_ge += 1
            p_emp = cnt_ge / N_PERM
            null_mean = null_sum / N_PERM
            if obs == 0:
                fold = 0.0
            elif null_mean > 0:
                fold = obs / null_mean
            else:
                fold = None
            rows.append({"graph": label, "gene": g, "degree": k,
                         "observed_myeloid_n": obs_n,
                         "observed_myeloid_frac": round(obs, 4),
                         "hyper_p": round(hyper_p, 6),
                         "null_mean_frac": round(null_mean, 5) if null_mean else 0.0,
                         "fold_enrichment": round(fold, 2) if fold is not None else "NA",
                         "p_empirical": p_emp,
                         "p_bh_hyper": None, "p_bh_perm": None})

    for label, key in (("full_physical", "p_bh_hyper"), ("score_ge_700", "p_bh_perm")):
        block = [r for r in rows if r["graph"] == label]
        bh_h = benjamini_hochberg([r["hyper_p"] for r in block])
        bh_p = benjamini_hochberg([r["p_empirical"] for r in block])
        for r, a, b in zip(block, bh_h, bh_p):
            r["p_bh_hyper"] = round(a, 4)
            r["p_bh_perm"] = round(b, 4)

    # OmniPath comparison on the full-physical block
    omni = {}
    with open(TAB / "TableS106_myeloid_neighborhood_enrichment.csv",
              encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            omni[r["gene"]] = (float(r["fold_enrichment"]), float(r["p_bh"]))

    for r in rows:
        if r["gene"] in omni and r["graph"] == "full_physical":
            of, op = omni[r["gene"]]
            sf, sp = r["fold_enrichment"], r["p_bh_hyper"]
            o_sig = op < 0.05 and isinstance(of, (int, float)) and of > 1
            s_sig = sp < 0.05 and isinstance(sf, (int, float)) and sf > 1
            r["omnipath_fold"] = of
            r["omnipath_p_bh"] = op
            r["cross_db_verdict"] = ("concordant-enriched" if o_sig and s_sig
                                     else "concordant-null" if not o_sig and not s_sig
                                     else "discordant")

    cols = ["graph", "gene", "degree", "observed_myeloid_n",
            "observed_myeloid_frac", "null_mean_frac", "fold_enrichment",
            "hyper_p", "p_bh_hyper", "p_empirical", "p_bh_perm",
            "omnipath_fold", "omnipath_p_bh", "cross_db_verdict"]
    with open(TAB / "TableS114_string_myeloid_recheck.csv", "w", newline="",
              encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in cols})

    print("\nfull-physical block (primary):")
    for r in rows:
        if r["graph"] == "full_physical":
            print(f"{r['gene']:>9} deg={r['degree']:>5} obs_n={r['observed_myeloid_n']:>2} "
                  f"fold={r['fold_enrichment']} hyper_p={r['hyper_p']} BH={r['p_bh_hyper']} "
                  f"| OmniPath fold={omni.get(r['gene'], ('?',))[0]} "
                  f"-> {r.get('cross_db_verdict', '')}")
    print("wrote TableS114_string_myeloid_recheck.csv")


if __name__ == "__main__":
    main()
