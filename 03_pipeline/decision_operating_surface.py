"""Power- and calibration-aware decision operating surface (v17, 2026-12-24).

Contribution
------------
Turns the study's central liability (corrector concordance is coupled to cohort
power and SoupX calibration rho) into an explicit, reusable statistical object:
a *decision operating surface* that predicts, from quantities observable before
validation (raw-significant base n, effect-size distribution, calibration rho),
the operating range of a dual-corrector gate -- its sensitivity, false-erasure
rate and corrector discordance -- without claiming absolute-truth accuracy.

Honest boundary (by construction):
  * All operating characteristics are expressed relative to the raw-significant
    set at FDR<0.05, NOT relative to an absolute or genotype-based truth.
  * The high-confidence consensus reference of TableS71 is deliberately NOT
    used here: because it is defined from both corrector arms' effect sizes,
    its PPV_dual_concordant=1.0 and delta_PPV=0 are constructive identities,
    not evidence that dual concordance beats a single corrector.
  * The external calibration of the *applicability domain* comes from the
    cross-cohort soup-mismatch gradient (TableS111b; CCC 0.41/0.59 matched ->
    0.38/0.40 cross-disease -> ~0 cross-compartment), which is independent of
    the 58 literature claims. Spike-in standards calibrate the corrector
    operating range (removal / collapse threshold), not per-claim verdict truth.

Outputs (05_report/tables/)
  TableS120_operating_surface_by_cohort.csv   six cohort x celltype surfaces
  TableS120b_power_calibration_surface.csv    power axis + rho axis
  TableS121_claim_decision_ledger.csv         58 claim decision objects
  TableS122_evidence_ceiling_registry.csv     8 evidence-layer ceiling tags
"""
from pathlib import Path
import csv
import json
import numpy as np
import pandas as pd

ROOT = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project")
TAB = ROOT / "05_report" / "tables"
ALPHA = 0.05
SEED = 42

CASES = [
    ("BP_pilot", "Fibroblast1", "Fibroblast1"),
    ("BP_pilot", "Keratinocyte1", "Keratinocyte1"),
    ("PSO_GSE162183", "fibroblast", "PSO_fibroblast"),
    ("PSO_GSE162183", "keratinocyte", "PSO_keratinocyte"),
    ("AD_GSE153760", "fibroblast", "AD_fibroblast"),
    ("AD_GSE153760", "keratinocyte", "AD_keratinocyte"),
]


def load_triplet(stem):
    d = {}
    for arm in ("raw", "DecontX", "SoupX"):
        f = TAB / f"ccs_input_{stem}_{arm}.csv"
        df = pd.read_csv(f).rename(columns={"log2FoldChange": "lfc"})
        d[arm] = df
    return d


# ---------------------------------------------------------------------------
# TableS120: per-cohort operating surface, relative to the raw-significant set
# ---------------------------------------------------------------------------
t70 = pd.read_csv(TAB / "TableS70_ccs_bootstrap_ci.csv").set_index(["cohort", "celltype"])
rows120 = []
for prefix, label, stem in CASES:
    d = load_triplet(stem)
    raw = d["raw"][["gene", "lfc", "padj"]].rename(columns={"lfc": "l_raw", "padj": "p_raw"})
    dx = d["DecontX"][["gene", "lfc", "padj"]].rename(columns={"lfc": "l_dx", "padj": "p_dx"})
    sx = d["SoupX"][["gene", "lfc", "padj"]].rename(columns={"lfc": "l_sx", "padj": "p_sx"})
    m = raw.merge(dx, on="gene", how="inner").merge(sx, on="gene", how="inner")
    m = m.loc[(m["p_raw"] < ALPHA)].reset_index(drop=True)
    n = len(m)
    k_dx = (m["p_dx"] < ALPHA).fillna(False).to_numpy()
    k_sx = (m["p_sx"] < ALPHA).fillna(False).to_numpy()
    dual = k_dx & k_sx
    either = k_dx | k_sx
    neither = ~either
    discord = k_dx ^ k_sx
    l_raw = m["l_raw"].abs().fillna(0.0).to_numpy()

    def ret(mask):
        return float(mask.sum() / n) if n else np.nan

    key = (prefix, label)
    ccs = float(t70.loc[key, "mean_CCS"])
    ccs_lo = float(t70.loc[key, "CCS_CI_low"])
    ccs_hi = float(t70.loc[key, "CCS_CI_high"])
    n_unified = int(t70.loc[key, "n_raw_significant"])
    ccs_triplet = float(((k_dx.astype(int) + k_sx.astype(int)) / 2.0).mean())

    # effect-size strata within the raw-significant set
    hi = l_raw >= 1.0
    mid = (l_raw >= 0.5) & (l_raw < 1.0)
    low = l_raw < 0.5

    rows120.append(dict(
        cohort=prefix, celltype=label,
        n_raw_sig_unified=n_unified, n_raw_sig_triplet_intersection=n,
        mean_CCS_rawonly=round(ccs, 4), CCS_CI_low=round(ccs_lo, 4), CCS_CI_high=round(ccs_hi, 4),
        CCS_CI_width=round(ccs_hi - ccs_lo, 4),
        CCS_triplet_intersection=round(ccs_triplet, 4),
        CCS_denominator_shift=round(ccs_triplet - ccs, 4),
        median_abs_lfc_raw=round(float(np.median(l_raw)), 4),
        frac_lfc_ge_1=round(float(hi.mean()), 4),
        frac_lfc_05_1=round(float(mid.mean()), 4),
        frac_lfc_lt_05=round(float(low.mean()), 4),
        sensitivity_dual_vs_rawsig=round(ret(dual), 4),
        false_erasure_dual_vs_rawsig=round(ret(neither), 4),
        discordance_rate=round(ret(discord), 4),
        retained_by_DecontX_only=round(float((k_dx & ~k_sx).sum() / n), 4),
        retained_by_SoupX_only=round(float((k_sx & ~k_dx).sum() / n), 4),
        dual_retention_lfc_ge_1=round(float(dual[hi].mean()), 4) if hi.any() else np.nan,
        dual_retention_lfc_05_1=round(float(dual[mid].mean()), 4) if mid.any() else np.nan,
        dual_retention_lfc_lt_05=round(float(dual[low].mean()), 4) if low.any() else np.nan,
        reference="raw-significant set (FDR<0.05); operational, not absolute truth",
        note="CCS_rawonly from TableS70; operating rates on 3-arm intersection (inner join of raw/DecontX/SoupX universes); shift quantifies denominator sensitivity",
        seed=SEED,
    ))
df120 = pd.DataFrame(rows120)
df120.to_csv(TAB / "TableS120_operating_surface_by_cohort.csv", index=False)

# ---------------------------------------------------------------------------
# TableS120b: power axis (TableS79) and calibration axis (TableS66)
# ---------------------------------------------------------------------------
t79 = pd.read_csv(TAB / "TableS79_power_downsampling.csv")
power = []
for (ct, nbp, nhc), g in t79.groupby(["ct", "n_bp", "n_hc"]):
    r = g["retention"].to_numpy()
    power.append(dict(
        axis="power", celltype=ct, design=f"{nbp} BP vs {nhc} HC",
        n_draws=len(g), n_libraries=nbp + nhc,
        median_raw_sig=int(round(float(g["n_sig_raw"].median()))),
        mean_retention=round(float(r.mean()), 4),
        min_retention=round(float(r.min()), 4),
        q25_retention=round(float(np.percentile(r, 25)), 4),
        q75_retention=round(float(np.percentile(r, 75)), 4),
        max_retention=round(float(r.max()), 4),
        span_retention=round(float(r.max() - r.min()), 4),
        frac_draws_below_050=round(float((r < 0.5).mean()), 4),
        calibration_rho="not matched (SoupX default on filtered-only)",
        source="TableS79 (raw-only denominator)",
    ))
df_pow = pd.DataFrame(power).sort_values(["celltype", "n_libraries"])

t66 = pd.read_csv(TAB / "TableS66_soupx_matched_rho.csv")
coh66 = t66.loc[t66["metric"] == "cohort"]
gene66 = t66.loc[t66["metric"] == "gene"]
calib = []
for _, r in coh66.iterrows():
    g = gene66.loc[(gene66["rho"] == r["rho"]) & (gene66["celltype"] == r["celltype"])]
    s100 = g.loc[g["gene"].isin(["S100A8", "S100A9"]), ["lfc_raw", "lfc_cor"]]
    amp = (float(s100["lfc_cor"].max() - s100["lfc_raw"].max())
           if len(s100) else np.nan)
    calib.append(dict(
        axis="calibration_rho", celltype=r["celltype"],
        design=f"SoupX rho={r['rho']}", n_draws=np.nan, n_libraries=np.nan,
        median_raw_sig=int(r["n_sig_raw"]),
        mean_retention=round(float(r["retention"]), 4),
        min_retention=round(float(r["retention"]), 4),
        q25_retention=np.nan, q75_retention=np.nan,
        max_retention=round(float(r["retention"]), 4),
        span_retention=np.nan, frac_draws_below_050=np.nan,
        calibration_rho=float(r["rho"]),
        source=f"TableS66; S100A8/A9 max |LFC| shift vs raw = {amp:+.3f}",
    ))
df_cal = pd.DataFrame(calib)
df120b = pd.concat([df_pow, df_cal], ignore_index=True)
df120b.to_csv(TAB / "TableS120b_power_calibration_surface.csv", index=False)

# ---------------------------------------------------------------------------
# TableS122: evidence-layer ceiling registry (mandatory per-layer limits)
# ---------------------------------------------------------------------------
CEILINGS = [
    ("L1_dual_corrector_gate", "DecontX vs reduced-mode SoupX (plus scCDC arm)",
     "Within-data corrector concordance of a pseudobulk DE call (CCS, bootstrap CI)",
     "Cannot establish absolute RNA source or per-cell truth; SoupX on filtered-only runs at low rho (~0.01), so discordance is partly a calibration parameter.",
     "Decision-layer concordance screening only; never a standalone source attribution",
     "§2.13, §3.5, §3.13, §3.14, TableS70/S71"),
    ("L2_spike_in_truth", "Multinomial soup spike-in into matched / mismatched profiles",
     "Corrector operating range: removal fraction, housekeeping retention, per-cell error, 20% collapse threshold",
     "Relative admixture proportion, not allele-specific or genotype per-cell truth; source profiles share DecontX's mixture prior (upper bound at low contamination).",
     "Calibrate corrector operating range, NOT per-claim verdict accuracy",
     "§2.7, §3.6, §3.15, §3.17, TableS36-S38/S76-S80/S110-S111"),
    ("L3_cross_cohort_soup_mismatch", "Matched BP vs cross-disease AD vs cross-compartment PBMC soup",
     "Applicability domain: when per-cell calibration degrades (CCC 0.41/0.59 -> 0.38/0.40 -> ~0)",
     "Quantifies calibration collapse, not which of the 58 published claims is correct.",
     "External calibration of the decision framework's applicability domain",
     "§3.17, §3.18, TableS111/S111b"),
    ("L4_HPA_reference", "HPA v26.0 single-cell + IHC healthy-tissue reference",
     "Whether a gene's healthy-tissue expression pattern is compatible with the claimed lineage (15/24 consistent)",
     "Healthy reference cannot establish disease-induced source; IHC is protein-level localisation, not droplet-ambient allocation.",
     "Orthogonal compatibility check; flags disputed genes (S100A8/A9, CXCL9/CXCL10, IFI27)",
     "§2.17, §3.18, TableS113/S113b"),
    ("L5_STRING_OmniPath", "STRING v12.5 physical network + OmniPath",
     "Cross-database reproducibility of myeloid neighbourhood enrichment (S100A8/A9; TNFSF12 non-replication)",
     "Physical/functional association graph, NOT a misassignment detector; enrichment does not prove the RNA originated in myeloid cells.",
     "Cross-database corroboration of network context only",
     "§2.17, §3.18, TableS114"),
    ("L6_spatial_Visium", "GSE206391 (psoriasis/AD/LP) and GSE334710 (scleroderma)",
     "Whether the lesional myeloid gradient exists in tissue and whether keratin leakage is platform-bound (1.4-12.6%)",
     "Visium spots are mixtures and no ambient corrector is run on them; cannot arbitrate droplet-level per-gene attribution.",
     "Platform-bound plausibility check, not a droplet-corrector benchmark",
     "§2.17, §3.18, TableS115/S116"),
    ("L7_bulk_and_GWAS", "Bulk GSE280619 + FinnGen R11 BP locus",
     "Direction consistency of the bulk arm; hypothesis-generating locus-level overlap",
     "Bulk direction consistency is 49.4% with rho=-0.036 (descriptive only); FinnGen is locus-level, non-causal, Bonferroni context required.",
     "Hypothesis generation only; no causal or diagnostic claim",
     "§3.10, §3.18, TableS7/S8/S108"),
    ("L8_LOCO_and_DE_engines", "Leave-one-cohort-arm-out; DESeq2 / edgeR-QL / limma-voom",
     "Stability of the verdict distribution to removing one arm or swapping DE engine",
     "Robustness of the audit's own pipeline, not external validation of published claims; raw-significant universe size is engine-dependent.",
     "Internal robustness of the decision layer; report raw counts with the engine",
     "§2.19, §3.17, §3.19, TableS109/S118"),
]
df122 = pd.DataFrame(CEILINGS, columns=[
    "layer_id", "resource", "can_support", "cannot_support",
    "role_in_decision_layer", "manuscript_pointer"])
df122.to_csv(TAB / "TableS122_evidence_ceiling_registry.csv", index=False)

# ---------------------------------------------------------------------------
# TableS121: per-claim structured decision objects with mandatory ceiling tags
# ---------------------------------------------------------------------------
t85 = pd.read_csv(TAB / "TableS85_field_reanalysis_gene_verdicts.csv", dtype=str).fillna("")
t108 = pd.read_csv(TAB / "TableS108_candidate_prioritization.csv", dtype=str).fillna("")
t113 = pd.read_csv(TAB / "TableS113_hpa_orthogonal_validation.csv", dtype=str).fillna("")
t114 = pd.read_csv(TAB / "TableS114_string_myeloid_recheck.csv", dtype=str).fillna("")
t109 = pd.read_csv(TAB / "TableS109b_loco_claim_detail.csv", dtype=str).fillna("")

prio = {r["claim_id"]: r for r in t108.to_dict("records")}
hpa = {r["gene"]: r for r in t113.to_dict("records")}
string = {r["gene"]: r for r in t114.to_dict("records")}
loco_arm = {r["claim_id"]: r["arm"] for r in t109.to_dict("records")}

# evidence-layer ceiling tag chosen from the claim's own evidence, never stacked
def ceiling_for(gate, gene):
    if "NOT GATEABLE" in gate:
        return "L1-blocked: normalized/non-integer deposit; decision-layer gate not runnable"
    if "step-0" in gate or gate == "not-gated-celltype":
        return "L1-step0: raw-significant criterion failed under standardised pipeline"
    if "erased" == gate or "FAILS" in gate or "fails" in gate:
        return "L1-erased: no corrector retains FDR<0.05"
    if "tool-specific" in gate or "tool-dependent" in gate or "borderline" in gate:
        return "L1-discordant: corrector-dependent verdict; source unresolved without external anchor"
    if "robust" in gate:
        if gene in hpa and hpa[gene].get("verdict") == "discordant":
            return "L1-robust + L4-discordant: gate passes but healthy reference is incompatible/mixed"
        return "L1-robust + L8-internal: dual-corrector concordant; not absolute-truth validated"
    return "L0-undetermined"


def tier_for(gate):
    # Order mirrors ceiling_for() and the §2.16 LOCO classifier: category-gate
    # strings can contain both a tool/borderline qualifier and the word "robust"
    # in a parenthetical, so tool/borderline must be tested BEFORE robust.
    # Mapping: NOT GATEABLE -> T4; tool-specific/tool-dependent/borderline -> T2;
    # robust (once tool/borderline excluded) -> T1; everything else
    # (not-reproducible step-0, erased, FAILS/fails) -> T3.
    g = gate.lower()
    if "not gateable" in g or "not-gated-celltype" in g:
        return "T4_undetermined_gate_not_runnable"
    if "tool-specific" in g or "tool-dependent" in g or "borderline" in g:
        return "T2_hold_pending_orthogonal"
    if "robust" in g:
        return "T1_validate_candidate"
    return "T3_do_not_advance_as_stated"


rows121 = []
for r in t85.to_dict("records"):
    cid = r["claim_id"]
    gene = r["claimed_gene"]
    gate = r["gate_class"]
    p = prio.get(cid, {})
    h = hpa.get(gene, {})
    s = string.get(gene, {})
    rows121.append(dict(
        claim_id=cid, claimed_gene=gene, claimed_celltype=r["claimed_celltype"],
        our_celltype=r["our_celltype"], cohort=r["our_cohort"],
        gate_class=gate, CCS=r["CCS"], decision_tier=tier_for(gate),
        evidence_ceiling_tag=ceiling_for(gate, gene),
        hpa_verdict=h.get("verdict", "not-in-24-gene-HPA-set"),
        string_verdict=s.get("cross_db_verdict", "not-in-STRING-recheck-set"),
        hpa_cannot_support="healthy reference; cannot prove disease-induced RNA source" if h else "not applicable",
        string_cannot_support="association graph; not a misassignment detector" if s else "not applicable",
        evidence_layers=p.get("evidence_layers", ""),
        n_layers=p.get("n_layers", ""),
        loco_excluded_arm=loco_arm.get(cid, ""),
        applicability_domain="standardised filtered-only pseudobulk; power-/rho-dependent (TableS120/S120b)",
        caveat="corroboration layers are NOT summed into a credibility score (stacking != accuracy)",
    ))
df121 = pd.DataFrame(rows121)
df121.to_csv(TAB / "TableS121_claim_decision_ledger.csv", index=False)

# ---------------------------------------------------------------------------
# Console summary for manuscript integration
# ---------------------------------------------------------------------------
print("=== TableS120 operating surface (6 cohort x celltype) ===")
print(df120[["cohort", "celltype", "n_raw_sig_unified", "n_raw_sig_triplet_intersection",
             "mean_CCS_rawonly", "CCS_triplet_intersection", "CCS_denominator_shift",
             "sensitivity_dual_vs_rawsig", "false_erasure_dual_vs_rawsig",
             "discordance_rate", "CCS_CI_width"]].to_string(index=False))
print("\n=== TableS120b power axis ===")
print(df_pow[["celltype", "design", "n_draws", "median_raw_sig",
              "mean_retention", "min_retention", "max_retention", "span_retention",
              "frac_draws_below_050"]].to_string(index=False))
print("\n=== TableS120b calibration axis ===")
print(df_cal[["celltype", "design", "calibration_rho", "mean_retention", "source"]].to_string(index=False))
print("\n=== TableS121 decision tier counts ===")
print(df121["decision_tier"].value_counts().to_string())
print("ledger rows:", len(df121), "ceiling registry rows:", len(df122))
