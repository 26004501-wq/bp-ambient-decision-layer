"""Decision-level calibration of the Corrector Concordance Score (CCS).

Question addressed: is requiring concordance between two correctors actually
better than the usual single-corrector practice, and how uncertain is that
claim?  Because no absolute DE ground truth exists for the public cohorts, we
follow the precedent of the 2026 Nature Communications benchmark (Nie et al.)
and build a *high-confidence consensus reference* from the two corrector arms:

  consensus-DE  : |log2FC|>=0.5 with concordant sign in BOTH corrector arms
                  (effect-size based, so it is not identical to the FDR gate
                  being evaluated)
  consensus-null: |log2FC|<0.25 in BOTH corrector arms

The reference is a proxy, not truth; all resulting operating characteristics
are therefore conditional on this proxy and are labelled as such.

Outputs
  TableS70_ccs_bootstrap_ci.csv          gene-bootstrap CI for cohort CCS
  TableS71_decision_gate_calibration.csv PPV / sensitivity of single- vs
                                          dual-corrector decision gates
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project")
TAB = ROOT / "05_report" / "tables"
B = 2000
SEED = 42
ALPHA = 0.05
LFC_DE = 0.5
LFC_NULL = 0.25

CASES = [
    ("BP_pilot", "Fibroblast1", "Fibroblast1"),
    ("BP_pilot", "Keratinocyte1", "Keratinocyte1"),
    ("PSO_GSE162183", "fibroblast", "PSO_fibroblast"),
    ("PSO_GSE162183", "keratinocyte", "PSO_keratinocyte"),
    ("AD_GSE153760", "fibroblast", "AD_fibroblast"),
    ("AD_GSE153760", "keratinocyte", "AD_keratinocyte"),
]

rng = np.random.default_rng(SEED)


def load_triplet(stem):
    d = {}
    for arm in ("raw", "DecontX", "SoupX"):
        f = TAB / f"ccs_input_{stem}_{arm}.csv"
        d[arm] = pd.read_csv(f).rename(columns={"log2FoldChange": "lfc"})
    return d


def ci_from_boot(vals, boots):
    lo, hi = np.percentile(boots, [2.5, 97.5])
    return float(vals), float(lo), float(hi)


boot_rows, gate_rows = [], []
for prefix, label, stem in CASES:
    d = load_triplet(stem)
    raw = d["raw"][["gene", "padj"]].rename(columns={"padj": "p_raw"})
    dx = d["DecontX"][["gene", "padj", "lfc"]].rename(columns={"padj": "p_dx", "lfc": "l_dx"})
    sx = d["SoupX"][["gene", "padj", "lfc"]].rename(columns={"padj": "p_sx", "lfc": "l_sx"})
    m = raw.merge(dx, on="gene").merge(sx, on="gene")
    sig = (m["p_raw"] < ALPHA).fillna(False).to_numpy()
    m = m.loc[sig].reset_index(drop=True)
    n = len(m)
    if n < 20:
        continue

    p_dx = m["p_dx"].fillna(1.0).to_numpy()
    p_sx = m["p_sx"].fillna(1.0).to_numpy()
    l_dx = m["l_dx"].fillna(0.0).to_numpy()
    l_sx = m["l_sx"].fillna(0.0).to_numpy()
    keep_dx = p_dx < ALPHA
    keep_sx = p_sx < ALPHA
    ccs = (keep_dx.astype(int) + keep_sx.astype(int)) / 2.0

    # ---- gene-bootstrap CI for mean CCS and verdict fractions -------------
    idx = rng.integers(0, n, size=(B, n))
    boot_mean = ccs[idx].mean(axis=1)
    point, lo, hi = ci_from_boot(ccs.mean(), boot_mean)
    boot_rows.append(dict(cohort=prefix, celltype=label, n_raw_significant=n,
                          mean_CCS=round(point, 4), CCS_CI_low=round(lo, 4),
                          CCS_CI_high=round(hi, 4), seed=SEED, B=B))

    # ---- high-confidence consensus reference ------------------------------
    same_sign = np.sign(l_dx) == np.sign(l_sx)
    consensus_de = same_sign & (np.minimum(abs(l_dx), abs(l_sx)) >= LFC_DE)
    consensus_null = np.maximum(abs(l_dx), abs(l_sx)) < LFC_NULL
    usable = consensus_de | consensus_null
    if consensus_de.sum() < 5:
        continue

    def ppv(mask):
        denom = mask.sum()
        return float((mask & consensus_de).sum() / denom) if denom else np.nan

    # single-corrector practice: gene retained by one corrector is certified
    ppv_dx, ppv_sx, ppv_both = ppv(keep_dx), ppv(keep_sx), ppv(keep_dx & keep_sx)
    best_single = max(ppv_dx, ppv_sx)
    delta = ppv_both - best_single
    sens_both = float((consensus_de & keep_dx & keep_sx).sum() / consensus_de.sum())
    false_erasure = float((consensus_de & ~keep_dx & ~keep_sx).sum() / consensus_de.sum())
    ppv_single_random = float((consensus_de & (keep_dx | keep_sx)).sum()
                              / (keep_dx | keep_sx).sum())

    # bootstrap of delta-PPV and PPV_both on the same resampled gene index
    b_delta, b_both = [], []
    for bi in idx:
        kd, ks = keep_dx[bi], keep_sx[bi]
        cd = consensus_de[bi]
        pb = float((kd & ks & cd).sum() / max((kd & ks).sum(), 1))
        s1 = float((kd & cd).sum() / max(kd.sum(), 1))
        s2 = float((ks & cd).sum() / max(ks.sum(), 1))
        b_both.append(pb)
        b_delta.append(pb - max(s1, s2))

    def rng3(x, boots):
        a, b = np.percentile(boots, [2.5, 97.5])
        return round(float(x), 4), round(float(a), 4), round(float(b), 4)

    pv, pl, ph = rng3(ppv_both, b_both)
    dv, dl, dh = rng3(delta, b_delta)
    gate_rows.append(dict(
        cohort=prefix, celltype=label, n_raw_significant=n,
        n_consensus_DE=int(consensus_de.sum()), n_consensus_null=int(consensus_null.sum()),
        PPV_single_DecontX=round(ppv_dx, 4), PPV_single_SoupX=round(ppv_sx, 4),
        PPV_single_either=round(ppv_single_random, 4),
        PPV_dual_concordant=pv,
        PPV_dual_CI_low=pl, PPV_dual_CI_high=ph,
        delta_PPV_over_best_single=dv, delta_PPV_CI_low=dl, delta_PPV_CI_high=dh,
        sensitivity_dual=round(sens_both, 4),
        false_erasure_rate=round(false_erasure, 4),
        reference="high-confidence two-corrector consensus (proxy, not absolute truth)",
        B=B, seed=SEED))

pd.DataFrame(boot_rows).to_csv(TAB / "TableS70_ccs_bootstrap_ci.csv", index=False)
pd.DataFrame(gate_rows).to_csv(TAB / "TableS71_decision_gate_calibration.csv", index=False)
print("wrote TableS70 (%d rows), TableS71 (%d rows)" % (len(boot_rows), len(gate_rows)))
print(pd.DataFrame(gate_rows)[["cohort", "celltype", "PPV_dual_concordant",
                               "delta_PPV_over_best_single", "sensitivity_dual"]].to_string(index=False))
