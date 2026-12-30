#!/usr/bin/env python3
"""Strict manuscript<->table consistency checker (P3 gate).

Every numeric claim that the field manuscript makes about its own tables is
re-derived from the tables/logs here and asserted against the manuscript text.
Run after ANY table or manuscript edit; non-zero exit means the manuscript and
the data disagree. This is the mechanical half of "strictly re-verify all
results" -- it does not judge the science, only the arithmetic and provenance.

Checks implemented:
  1. TableS85 == gate tables (TableS88/S92/S93/S87/S91) for every mapped row
  2. verdict distribution (robust/published/unclaimed/tool-dep/erased/step-0/
     ungatable/borderline/fails/outside) == manuscript R2 + abstract wording
  3. fibroblast / keratinocyte breakdowns == manuscript R3
  4. S07 design facts (units, patients, exclusions) == v2.1 log
  5. S07 gate numbers quoted in R3/R5 == TableS93
  6. replication-arm numbers quoted in R5 == TableS92
  7. discovery-arm numbers quoted in R5 == TableS88
  8. LYZ probe (library + subject level) == TableS96b / TableS96c
  9. ISGhi composition == TableS99b
  10. CCL19 statistics == TableS98b
  11. contamination ranges quoted in R3/abstract == contamination tables
  12. stale-number tripwires (values that must NOT appear any more)
"""
import csv, re, subprocess, sys
from pathlib import Path
from collections import Counter

ROOT = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project")
TAB = ROOT / "05_report/tables"
MS = ROOT / "05_report/field_reanalysis_manuscript.md"
LOG_S07 = ROOT / "04_results/field_s07_gse328048_v2.log"

text = MS.read_text(encoding="utf-8")
fails, oks = [], []

def check(name, cond, detail=""):
    (oks if cond else fails).append((name, detail))

def load(p):
    with open(p, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))

def lineclass(r):
    g = r["gate_class"].strip().lower()
    if "not-reproducible" in g: return "not-reproducible"
    if "not gateable" in g or "not-gated" in g: return "ungatable"
    if "borderline" in g: return "borderline"
    if "fail" in g: return "fails"
    if "tool" in g: return "tool-dependent"
    if "robust" in g: return "robust"
    return "erased"

s85 = load(TAB / "TableS85_field_reanalysis_gene_verdicts.csv")
gates = {"S88": load(TAB / "TableS88_field_s08_gse220116_gate.csv"),
         "S92": load(TAB / "TableS92_field_s09s10_hs_replication.csv"),
         "S93": load(TAB / "TableS93_field_s07_gse328048_gate.csv"),
         "S87": load(TAB / "TableS87_field_s12_gse254542_gate.csv"),
         "S91": load(TAB / "TableS91_field_s06_gse150672_gate.csv")}

# ---- 1. TableS85 == gates --------------------------------------------------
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

def gate_for(r):
    src, cid = r["source"], r["claim_id"]
    g = r["claimed_gene"].strip().upper(); ct = r["our_celltype"].strip().lower()
    if src.startswith("S07 AD 2026"):
        ct2, con = S07_CONTRAST[cid]
        for x in gates["S93"]:
            if x["claimed_gene"].strip().upper() == g and x["our_celltype"].strip().lower() == ct2 \
               and x["contrast"].strip() == con: return x
    elif "replication" in src:
        for x in gates["S92"]:
            if x["claimed_gene"].strip().upper() == g and x["our_celltype"].strip().lower() == ct: return x
    elif src.startswith("Kim 2023 HS"):
        for x in gates["S88"]:
            if x["claimed_gene"].strip().upper() == g and x["our_celltype"].strip().lower() == ct: return x
    elif "Kersh" in src:
        for x in gates["S87"]:
            if x["claimed_gene"].strip().upper() == g and x["our_celltype"].strip().lower() == ct: return x
    elif "Hughes" in src:
        for x in gates["S91"]:
            if x["claimed_gene"].strip().upper() == g and x["our_celltype"].strip().lower() == ct: return x
    return None

drift = []
for r in s85:
    gr = gate_for(r)
    if gr is None: continue
    for f85 in ("raw_lfc", "raw_padj", "decontx_padj", "soupx_padj", "CCS"):
        if r[f85].strip() != gr.get(f85, "").strip():
            drift.append((r["claim_id"], f85, r[f85], gr.get(f85)))
check("TableS85 == gate tables", not drift, f"{len(drift)} drifting fields {drift[:4]}")

# ---- 2/3. distribution ----------------------------------------------------
c = Counter(lineclass(r) for r in s85)
pub = [r for r in s85 if lineclass(r) == "robust" and not any(
    t in r["gate_class"].lower() for t in ("inverse", "out-of-claim"))]
fib, ker = Counter(), Counter()
for r in s85:
    t = "fib" if "fibroblast" in r["our_celltype"].lower() else (
        "ker" if "keratinocyte" in r["our_celltype"].lower() else "other")
    (fib if t == "fib" else ker if t == "ker" else Counter())[lineclass(r)] += 1
check("58 rows total", len(s85) == 58, f"{len(s85)}")
check("robust rows", c["robust"] == 15, f"{c['robust']} (manuscript says 15)")
check("published robust", len(pub) == 11, f"{len(pub)} (manuscript says 11)")
check("unclaimed robust", c["robust"] - len(pub) == 4, f"{c['robust']-len(pub)}")
check("tool-dependent", c["tool-dependent"] == 9, f"{c['tool-dependent']} (manuscript says 9)")
check("erased", c["erased"] == 1, f"{c['erased']}")
check("step-0", c["not-reproducible"] == 24, f"{c['not-reproducible']} (manuscript says 24)")
check("ungatable+outside", c["ungatable"] == 5, f"{c['ungatable']}")
check("borderline/fails", c["borderline"] == 2 and c["fails"] == 2, f"{c['borderline']}/{c['fails']}")
check("gateable raw-significant = 29",
      len(s85) - c["not-reproducible"] - c["ungatable"] == 29,
      f"{len(s85)-c['not-reproducible']-c['ungatable']}")
check("fib breakdown 11/2/4/1/11/4",
      (fib["robust"], fib["borderline"], fib["tool-dependent"], fib["erased"],
       fib["not-reproducible"], fib["ungatable"]) == (11, 2, 4, 1, 11, 4),
      f"fib={dict(fib)}")
check("ker breakdown 4/5/2/13",
      (ker["robust"], ker["tool-dependent"], ker["fails"], ker["not-reproducible"]) == (4, 5, 2, 13),
      f"ker={dict(ker)}")

# manuscript wording must match the computed numbers
for frag, want in [("**15 robust-class rows**", True), ("**9 tool-dependent**", True),
                   ("**24 not-reproducible at step 0 (41%)**", True),
                   ("11 published claims — 9 gene-level plus 2 category-level", True),
                   ("11 were robust-class — 9 published claims", True),
                   ("4 were tool-specific and 1 erased; 11 failed at step 0", True),
                   ("29 gateable rows that reached raw significance", True)]:
    check(f"manuscript contains: {frag[:48]}", (frag in text) == want)

# ---- 4. S07 design facts from log ----------------------------------------
log = LOG_S07.read_text(encoding="utf-8", errors="replace") if LOG_S07.exists() else ""
check("S07 log: 72 subjects", "subjects: 72" in log)
check("S07 log: paired units 60 / 30 patients", "paired units=60 patients=30" in log)
check("S07 log: between-subject 62 units", "between-subject units=62" in log)
check("S07 log: mixed patients excluded",
      "mixed-subject patients excluded: 6726,6788,7824" in log)
check("S07 ker Les-vs-Control raw-sig 5719", "raw-sig=5719" in log)

# ---- 5/6/7. quoted gate numbers ------------------------------------------
def find_row(rows, gene, ct, contrast=None):
    for x in rows:
        if x["claimed_gene"].strip().upper() == gene.upper() and x["our_celltype"].strip().lower() == ct.lower():
            if contrast is None or x.get("contrast", "").strip() == contrast: return x
    return None

r38 = find_row(gates["S92"], "POSTN", "Fibroblast")
check("POSTN replication is tool-specific", r38 and r38["gate_class"] == "tool-specific",
      r38["gate_class"] if r38 else "row missing")
check("manuscript quotes POSTN 0.0277/0.025/0.132",
      "padj 0.0277; SoupX 0.025; DecontX 0.132" in text)
for g, pv in [("IL6", "0.124"), ("IL11", "0.671"), ("IL24", "0.566")]:
    row = find_row(gates["S92"], g, "Fibroblast")
    check(f"replication {g} padj {pv}", row and row["raw_padj"].strip() == pv,
          row["raw_padj"] if row else "missing")
check("manuscript quotes 0.124/0.671/0.566", "IL6 padj 0.124; IL11 0.671; IL24 0.566" in text)
r22 = find_row(gates["S88"], "IL24", "Fibroblast")
check("IL24 discovery robust", r22 and r22["gate_class"] == "robust", r22["gate_class"] if r22 else "?")
r24 = find_row(gates["S88"], "IL1B", "Keratinocyte")
check("IL1B discovery step-0", r24 and "not-reproducible" in r24["gate_class"],
      r24["gate_class"] if r24 else "?")

# ---- 8. LYZ probe --------------------------------------------------------
p96c = load(TAB / "TableS96c_field_s07_lyz_probe_patient.csv")
fib_probe = [r for r in p96c if r["celltype"] == "Fibroblast"][0]
ker_probe = [r for r in p96c if r["celltype"] == "Keratinocyte"][0]
check("probe n = 72 subjects", fib_probe["n"] == "72", fib_probe["n"])
check("fib probe rho 0.315", fib_probe["spearman_rho"] == "0.315", fib_probe["spearman_rho"])
check("ker probe rho 0.18", ker_probe["spearman_rho"] == "0.18", ker_probe["spearman_rho"])
check("manuscript quotes subject-level probe",
      "ρ = 0.315, p = 0.007" in text and "ρ = 0.18, p = 0.13" in text)

# ---- 9. ISGhi composition ------------------------------------------------
s99b = load(TAB / "TableS99b_field_s13_isg_subset_composition.csv")
hi_sc = sum(int(r["ISGhi"]) for r in s99b if r["grp"] == "SCLE")
hi_hc = sum(int(r["ISGhi"]) for r in s99b if r["grp"] == "HC")
check("ISGhi 1141 SCLE + 1 HC", (hi_sc, hi_hc) == (1141, 1), f"{hi_sc}/{hi_hc}")
check("manuscript quotes 1,141/1,142", "1,141/1,142" in text)

# ---- 10. CCL19 stats -----------------------------------------------------
s98b = load(TAB / "TableS98b_field_s12_ccl19_stats.csv")
pv = {r["test"]: r["p_value"] for r in s98b}
check("paired p=0.03125", pv.get("paired_wilcoxon") == "0.03125", pv.get("paired_wilcoxon"))
check("manuscript quotes paired 0.031", "paired Wilcoxon p = 0.031" in text)

# ---- 11. contamination ranges -------------------------------------------
def contam(cohort):
    import glob, os
    hits = glob.glob(str(TAB / f"TableS{cohort}_field_*contamination.csv"))
    if not hits:
        raise FileNotFoundError(f"no contamination table for cohort {cohort}")
    return load(hits[0])
les_fib, hs_ad_ker = [], []
for cohort in ("87", "88", "89", "91", "92", "93"):
    for r in contam(cohort):
        v = float(r["mean_contamination"]); g = r["group"].strip()
        if r["celltype"].startswith("Fibroblast") and g in ("affected", "LS", "SCLE", "PSO", "Les"):
            les_fib.append(v)
        if r["celltype"].startswith("Keratinocyte") and cohort in ("88", "92", "93"):
            hs_ad_ker.append(v)
check("lesional fibroblast range 0.03-0.26",
      round(min(les_fib), 2) == 0.03 and round(max(les_fib), 2) == 0.26,
      f"{min(les_fib):.3f}-{max(les_fib):.3f}")
check("HS+AD keratinocyte range 0.08-0.34",
      round(min(hs_ad_ker), 2) == 0.08 and round(max(hs_ad_ker), 2) == 0.34,
      f"{min(hs_ad_ker):.3f}-{max(hs_ad_ker):.3f}")
check("manuscript quotes those ranges",
      "0.08–0.34" in text and "0.03 to 0.26" in text and "0.03–0.26" in text)

# ---- 12. stale tripwires -------------------------------------------------
for bad in ["27 of 58", "16 robust-class", "12 published claims", "IL6 padj 0.112",
            "padj 0.85–0.86", "116 library-level units", "0.03–0.36", "9 of the 34",
            "99 robust / 36 tool-dependent / 73 erased", "25 / 3 / 8 PROGENy",
            "median degree 68", "not flagged as secreted",
            "CD4 T cells; CCL26", "NK-cell partners",
            "POSTN robust", "S09S10 数值逐位复现"]:  # audit v4 M5/M6
    check(f"stale value absent: {bad}", bad not in text)


# ================= P3 network layer (added 2026-12-17) =====================
v15 = (ROOT / "05_report/methods_manuscript.md").read_text(encoding="utf-8")
t100 = load(TAB / "TableS100_network_activity_differential.csv")
t101 = load(TAB / "TableS101_network_activity_ccs.csv")
t102 = load(TAB / "TableS102_network_algorithm_concordance.csv")
t103 = load(TAB / "TableS103_network_activity_unit_scores_bp.csv")
t104 = load(TAB / "TableS104_claim_lr_evidence.csv")
t105 = load(TAB / "TableS105_claim_ppi_stats.csv")
t106 = load(TAB / "TableS106_myeloid_neighborhood_enrichment.csv")
t107 = load(TAB / "TableS107_claim_network_membership.csv")
t108 = load(TAB / "TableS108_candidate_prioritization.csv")

m100 = sorted({r["method"] for r in t100})
check("TableS100 methods = 5 statistics algorithms",
      m100 == ["corr_wsum", "mlm", "norm_wsum", "ulm", "wsum"], str(m100))
check("TableS100 rows = 9820", len(t100) == 9820, str(len(t100)))
check("TableS103 methods = gsva/ssgsea/aucell",
      sorted({r["method"] for r in t103}) == ["aucell", "gsva", "ssgsea"],
      str(sorted({r["method"] for r in t103})))
check("TableS103 units = 26", len({r["condition"] for r in t103 if r.get("condition")}) == 26,
      str(len({r["condition"] for r in t103 if r.get("condition")})))

# audit v3 blocker: the consensus must count RAW-SIGNIFICANT units only; step-0
# units are reported separately and must never be folded into "erased".
# TableS101b is the deduplicated raw-significant consensus written by
# network_activity.R; TableS101 keeps the per-method rows (with step-0 labels).
t101b = load(TAB / "TableS101b_activity_consensus_rawsig_only.csv")
cons = {}
for r in t101b:
    cons[(r["resource"], r["consensus"])] = cons.get((r["resource"], r["consensus"]), 0) + 1
check("activity consensus DoRothEA 112/43/10 (raw-sig units)",
      (cons.get(("DoRothEA", "robust")), cons.get(("DoRothEA", "tool-dependent")),
       cons.get(("DoRothEA", "erased"))) == (112, 43, 10), str(cons))
check("activity consensus PROGENy 27/3/3 (raw-sig units)",
      (cons.get(("PROGENy", "robust")), cons.get(("PROGENy", "tool-dependent")),
       cons.get(("PROGENy", "erased"))) == (27, 3, 3), str(cons))
_doro = sum(v for (rs, _), v in cons.items() if rs == "DoRothEA")
_prog = sum(v for (rs, _), v in cons.items() if rs == "PROGENy")
check("DoRothEA raw-sig units 165 -> 32.1% not surviving both",
      _doro == 165 and round(100 * (43 + 10) / _doro, 1) == 32.1, str(_doro))
check("PROGENy raw-sig units 33 -> 18.2% not surviving both",
      _prog == 33 and round(100 * (3 + 3) / _prog, 1) == 18.2, str(_prog))
check("unique sources 72 TFs / 11 pathways",
      len({r["source"] for r in t101b if r["resource"] == "DoRothEA"}) == 72
      and len({r["source"] for r in t101b if r["resource"] == "PROGENy"}) == 11,
      f"{len({r['source'] for r in t101b if r['resource'] == 'DoRothEA'})}/"
      f"{len({r['source'] for r in t101b if r['resource'] == 'PROGENy'})}")
check("TableS101 carries step-0 labels (not erased)",
      sum(1 for r in t101 if r["consensus"] == "not-reproducible-at-step-0") > 0,
      str(sum(1 for r in t101 if r["consensus"] == "not-reproducible-at-step-0")))
check("expression means <= data-layer max 9.135",
      max(float(r["bp_gene_max_mean"]) for r in t104 if r["bp_gene_max_mean"]) <= 9.1351,
      str(max(float(r["bp_gene_max_mean"]) for r in t104 if r["bp_gene_max_mean"])))

import statistics as _st
def med(vals): return round(_st.median(vals), 3)
prog = [float(r["spearman_rho"]) for r in t102 if r["resource"] == "PROGENy"]
doro = [float(r["spearman_rho"]) for r in t102 if r["resource"] == "DoRothEA"]
pj = [float(r["jaccard_significant"]) for r in t102
      if r["resource"] == "PROGENy" and r["jaccard_significant"] not in ("", "NA")]
dj = [float(r["jaccard_significant"]) for r in t102
      if r["resource"] == "DoRothEA" and r["jaccard_significant"] not in ("", "NA")]
check("PROGENy median rho 0.92-0.94", 0.92 <= med(prog) <= 0.94, str(med(prog)))
check("DoRothEA median rho 0.86-0.87", 0.86 <= med(doro) <= 0.87, str(med(doro)))
check("DoRothEA worst pair rho 0.185", round(min(doro), 3) == 0.185, str(round(min(doro), 3)))
check("PROGENy median Jaccard 0.86-1.00", 0.86 <= med(pj) <= 1.0, str(med(pj)))
check("DoRothEA median Jaccard 0.45-0.62", 0.45 <= med(dj) <= 0.62, str(med(dj)))
check("TableS102 pairs = 360", len(t102) == 360, str(len(t102)))

lyz = [r for r in t104 if r["gene"] == "LYZ"]
check("LYZ has 0 intercell partners", all(r["n_partners"] == "0" for r in lyz),
      str({r["n_partners"] for r in lyz}))
check("LYZ secreted state = no_annotation (absence, not non-secretion)",
      all(r["secreted"] == "no_annotation" for r in lyz),
      str({r["secreted"] for r in lyz}))
check("LYZ BP max celltype = Macrophage_DC",
      all(r["bp_gene_max_celltype"] == "Macrophage_DC" for r in lyz),
      str({r["bp_gene_max_celltype"] for r in lyz}))
fn12 = [r for r in t104 if r["gene"] == "TNFRSF12A"]
check("TNFRSF12A not secreted (receptor)",
      all(r["secreted"].strip().upper() == "FALSE" for r in fn12),
      str({r["secreted"] for r in fn12}))
tnf12 = [r for r in t104 if r["gene"] == "TNFSF12"]
check("TNFSF12 secreted TRUE + 12 partners + basophil max",
      all(r["secreted"].strip().upper() == "TRUE" and r["n_partners"] == "12"
          and r["bp_gene_max_celltype"] == "Basophil" for r in tnf12),
      str({(r["secreted"], r["n_partners"], r["bp_gene_max_celltype"]) for r in tnf12}))
check("TableS104: 50 rows, 46 with >=1 partner",
      len(t104) == 50 and sum(1 for r in t104 if int(r["n_partners"]) > 0) == 46,
      f"{len(t104)}/{sum(1 for r in t104 if int(r['n_partners'])>0)}")
check("TableS105: 24 claim genes, all in PPI",
      len(t105) == 24 and all(r["in_ppi"] == "TRUE" for r in t105), str(len(t105)))
degs = sorted(int(r["degree"]) for r in t105)
_n = len(degs)
_med = degs[_n//2] if _n % 2 else (degs[_n//2 - 1] + degs[_n//2]) / 2
check("median PPI degree 66.5 (true median)", _med == 66.5, str(_med))

def row106(g): return [r for r in t106 if r["gene"] == g][0]
check("S100A8 fold 8.34 p 0.003 BH 0.024",
      row106("S100A8")["fold_enrichment"] == "8.34" and row106("S100A8")["p_empirical"] == "0.003"
      and row106("S100A8")["p_bh"] == "0.024", row106("S100A8")["p_bh"])
check("S100A9 fold 7.66 p 0.007", row106("S100A9")["fold_enrichment"] == "7.66"
      and row106("S100A9")["p_empirical"] == "0.007", row106("S100A9")["fold_enrichment"])
check("TNFSF12 fold 30.02 p 0.011 BH 0.0293",
      row106("TNFSF12")["fold_enrichment"] == "30.02" and row106("TNFSF12")["p_empirical"] == "0.011"
      and row106("TNFSF12")["p_bh"] == "0.0293", row106("TNFSF12")["p_bh"])
check("weights table exists with 14 layers",
      (TAB / "TableS108b_priority_weights.csv").exists()
      and len(load(TAB / "TableS108b_priority_weights.csv")) == 14)
check("LYZ 0/68 neighbours p 1", row106("LYZ")["observed_myeloid_n"] == "0"
      and row106("LYZ")["n_neighbors"] == "68" and row106("LYZ")["p_empirical"] == "1")
check("CCL19 0/53 and APOD 0/24",
      row106("CCL19")["observed_myeloid_n"] == "0" and row106("APOD")["observed_myeloid_n"] == "0")
check("TableS107: 24 genes, 14 with TF regulon, 19 with pathway",
      len(t107) == 24 and sum(1 for r in t107 if int(r["n_tf_regulons"]) > 0) == 14
      and sum(1 for r in t107 if int(r["n_pathways"]) > 0) == 19, str(len(t107)))

tnc = [r for r in t108 if r["claim_id"] == "C06"][0]
check("TNC (C06) score 9 with gwas_bonferroni",
      tnc["priority_score"] == "9" and "gwas_bonferroni" in tnc["evidence_layers"],
      f"{tnc['priority_score']} {tnc['evidence_layers']}")
ccl26 = [r for r in t108 if r["claim_id"] == "C05"][0]
check("CCL26 GWAS is looked-up only (no bonus)",
      "gwas_looked_up_ns" in ccl26["evidence_layers"] and "gwas_bonferroni" not in ccl26["evidence_layers"],
      ccl26["evidence_layers"])
check("TableS108 rows = 50", len(t108) == 50, str(len(t108)))

# manuscript must quote these
for frag in ["0.92–0.94", "0.86–0.87", "ρ = 0.185", "0.66 (DoRothEA, BP fibroblast",
             "112 robust / 43 corrector-dependent / 10 erased", "27 / 3 / 3",
             "32.1%", "18.2%", "43 DoRothEA, 3 PROGENy", "70 DoRothEA / 5 PROGENy", "72 unique TFs",
             "median degree 66.5", "BH-adjusted 0.024", "TableS108b_priority_weights.csv",
             "no annotated intercellular-communication edges",
             "fold 8.3", "fold 7.7", "fold 30.0", "0/68", "p = 1",
             "TNC as the only claim carrying the full evidence stack",
             "1,000"]:
    check(f"field manuscript quotes: {frag[:44]}", frag in text)
for frag in ["0.92–0.94", "0.86–0.87", "112 robust / 43 corrector-dependent / 10 erased",
             "32.1%", "18.2%", "Superseded 2026-12-17", "### 3.16",
             "TableS108b_priority_weights.csv", "basophil expression maximum"]:
    check(f"v15 quotes: {frag[:44]}", frag in v15)


t106b = load(TAB / "TableS106b_immune_panel_sensitivity.csv")
def row106b(g): return [r for r in t106b if r["gene"] == g][0]
check("TableS106b: S100A8 p 0.0535 fold 7.17",
      row106b("S100A8")["p_empirical"] == "0.0535" and row106b("S100A8")["fold_enrichment"] == "7.17",
      f"{row106b('S100A8')['p_empirical']} / {row106b('S100A8')['fold_enrichment']}")
check("TableS106b: S100A9 p 0.07 fold 5.05",
      row106b("S100A9")["p_empirical"] == "0.07" and row106b("S100A9")["fold_enrichment"] == "5.05",
      f"{row106b('S100A9')['p_empirical']} / {row106b('S100A9')['fold_enrichment']}")
check("TableS106b: LYZ/TNFSF12 zero neighbours p 1",
      row106b("LYZ")["observed_immune_n"] == "0" and row106b("TNFSF12")["observed_immune_n"] == "0"
      and row106b("LYZ")["p_empirical"] == "1" and row106b("TNFSF12")["p_empirical"] == "1")
for frag in ["p = 0.054", "p = 0.070", "645–704 genes"]:
    check(f"field manuscript quotes: {frag}", frag in text)
check("v15 quotes sensitivity p-values", "p = 0.054 / 0.070" in v15)
check("v15 quotes power caveat", "645–704 genes" in v15)


# ============ audit v4 regression guards (2026-12-17) ======================
# M1: step-0 activity rows must not carry a corrector-retention CCS.
t101_v4 = load(TAB / "TableS101_network_activity_ccs.csv")
step0_rows = [r for r in t101_v4 if r.get("raw_sig") == "FALSE"]
rawsig_rows = [r for r in t101_v4 if r.get("raw_sig") == "TRUE"]
check("audit-v4 M1: step-0 activity rows have empty ccs_activity",
      all(r.get("ccs_activity", "") in ("", "NA") for r in step0_rows)
      and len(step0_rows) > 0,
      f"{sum(1 for r in step0_rows if r.get('ccs_activity','') not in ('','NA'))} step-0 rows still scored")
check("audit-v4 M1: raw-significant rows keep a numeric ccs_activity",
      all(r.get("ccs_activity", "") not in ("", "NA") for r in rawsig_rows)
      and len(rawsig_rows) > 0)
# M2: S101b carries the per-unit step-0 method count and exact denominators.
t101b_v4 = load(TAB / "TableS101b_activity_consensus_rawsig_only.csv")
check("audit-v4 M2: S101b has n_step0_methods column",
      "n_step0_methods" in t101b_v4[0], str(list(t101b_v4[0].keys())))
check("audit-v4 M2: 165 DoRothEA + 33 PROGENy raw-sig units",
      sum(1 for r in t101b_v4 if r["resource"] == "DoRothEA") == 165
      and sum(1 for r in t101b_v4 if r["resource"] == "PROGENy") == 33)
# M3: the independent recheck script must use the current (not withdrawn)口径.
recheck_src = (ROOT / "03_pipeline/independent_recheck_p3.R").read_text(encoding="utf-8")
check("audit-v4 M3: recheck script asserts raw-sig-only consensus",
      "w[raw > 0]" in recheck_src and "112/43/10, PROGENy 27/3/3" in recheck_src
      and "99/36/73, PROGENy 25/3/8" not in recheck_src)
# TableS85 C38 note must not contradict the synced tool-specific verdict.
t85_v4 = load(TAB / "TableS85_field_reanalysis_gene_verdicts.csv")
c38 = [r for r in t85_v4 if r["claim_id"] == "C38"][0]
check("audit-v4: TableS85 C38 note consistent with tool-specific verdict",
      c38["gate_class"] == "tool-specific" and "flips to robust" not in c38.get("note", "")
      and "tool-specific" in c38.get("note", ""), c38.get("note", "")[:80])

# ============ computational-reinforcement guards (2026-12-17) ==============
t109 = load(TAB / "TableS109_loco_claim_robustness.csv")
rob109 = [int(r["n_robust"]) for r in t109]
drift109 = [abs(float(r["delta_robust_share"])) for r in t109]
s07_109 = [r for r in t109 if r["arm_excluded"].startswith("S07_")][0]
check("reinforce LOCO: nine arms re-tabulated", len(t109) == 9, str(len(t109)))
check("reinforce LOCO: robust count range 10-15",
      min(rob109) == 10 and max(rob109) == 15, f"{min(rob109)}-{max(rob109)}")
check("reinforce LOCO: max robust-share drift 0.0279",
      round(max(drift109), 4) == 0.0279, str(max(drift109)))
check("reinforce LOCO: S07 arm contributes five robust rows",
      int(s07_109["n_claims_excluded"]) == 16 and int(s07_109["n_robust"]) == 10)
for frag in ["10–15 robust claims", "0.0279", "2.79 percentage points",
             "15 robust, 9 tool-dependent"]:
    check(f"field manuscript quotes LOCO: {frag}", frag in text)
t110b = load(TAB / "TableS110b_myeloid_to_fibroblast_summary.csv")
dx110 = [r for r in t110b if r["tool"] == "DecontX"]
sx110 = [r for r in t110b if r["tool"] == "SoupX"]
sc110 = [r for r in t110b if r["tool"] == "scCDC"]
check("reinforce spike-in: 9 rows = 3 fractions x 3 tools",
      len(t110b) == 9 and all(len(x) == 3 for x in (dx110, sx110, sc110)))
check("reinforce spike-in: DecontX removes all added S100A8",
      all(float(r["S100A8_removal"]) >= 0.999 for r in dx110))
check("reinforce spike-in: DecontX loses >=93% of unspiked keratin panel",
      all(float(r["keratin_retention"]) <= 0.07 for r in dx110))
check("reinforce spike-in: housekeeping retention per tool",
      all(float(r["housekeeping_retention"]) >= 0.95 for r in dx110)
      and all(float(r["housekeeping_retention"]) >= 0.98 for r in sx110)
      and all(float(r["housekeeping_retention"]) >= 0.85 for r in sc110))
check("reinforce spike-in: SoupX myeloid removal 3-4%",
      all(0.03 <= float(r["myeloid_removal_fraction"]) <= 0.04 for r in sx110))
check("reinforce spike-in: scCDC removes no myeloid signal",
      all(float(r["myeloid_removal_fraction"]) == 0 for r in sc110))
for frag in ["93–99%", "6.9% / 6.1% / 1.3%", "25.6%/26.8%/27.6%"]:
    check(f"manuscript quotes reverse spike-in: {frag}", frag in text or frag in v15)
check("reinforcement figures present and non-empty",
      all((ROOT / f"05_report/field_figures/{fn}").stat().st_size > 10000
          for fn in ("FigF10_loco_claim_robustness.png",
                     "FigF11_myeloid_spikein_truth.png")))

# ============ novelty-anchoring guards (2026-12-17, round 6) ===============
t111b = load(TAB / "TableS111b_crosscohort_mismatch_summary.csv")
def row111b(src, tool, frac):
    return [r for r in t111b if r["source"] == src and r["tool"] == tool
            and r["fraction"] == frac][0]
ccc_m = float(row111b("matched_BP_keratinocyte", "DecontX", "0.05")["CCC"])
ccc_ad = float(row111b("mismatched_AD_keratinocyte", "DecontX", "0.05")["CCC"])
ccc_pb = float(row111b("mismatched_BP_PBMC_immune", "DecontX", "0.05")["CCC"])
check("mismatch: 24 tool runs = 3 sources x 2 frac x 2 tools x 2 seeds",
      len(t111b) == 12
      and sum(int(r["n"]) for r in t111b) == 24, str(len(t111b)))
check("mismatch: CCC gradient matched > cross-disease > cross-compartment",
      ccc_m > ccc_ad > ccc_pb and ccc_pb < 0.01,
      f"{ccc_m}>{ccc_ad}>{ccc_pb}")
rem_pb = float(row111b("mismatched_BP_PBMC_immune", "DecontX", "0.2")["spiked_removal"])
check("mismatch: DecontX immune-source removal < 25% at 20%", rem_pb < 0.25, str(rem_pb))
t113 = load(TAB / "TableS113_hpa_orthogonal_validation.csv")
vc = Counter(r["verdict"] for r in t113)
check("HPA: 24 claim genes scored", len(t113) == 24, str(len(t113)))
check("HPA: 15 consistent attributions", vc.get("consistent") == 15, str(dict(vc)))
cx = {r["gene"]: r["verdict"] for r in t113}
check("HPA: CXCL9/CXCL10 reference-supports-myeloid",
      cx.get("CXCL9") == "reference-supports-myeloid-not-target"
      and cx.get("CXCL10") == "reference-supports-myeloid-not-target")
check("HPA: LYZ attribution consistent with monocytes", cx.get("LYZ") == "consistent")
t113b = load(TAB / "TableS113b_hpa_dispute_genes.csv")
d113 = {r["gene"]: r["verdict"] for r in t113b}
check("HPA dispute: S100A8/S100A9 mixed, IFI27 target-supported",
      d113.get("S100A8") == "mixed" and d113.get("S100A9") == "mixed"
      and d113.get("IFI27") == "reference-supports-target-expression")
fib8 = [float(r["hpa_fibroblast_nCPM"]) for r in t113b if r["gene"] == "S100A8"][0]
check("HPA dispute: S100A8 fibroblast nCPM ~208", abs(fib8 - 208.3) < 1.0, str(fib8))
t114 = load(TAB / "TableS114_string_myeloid_recheck.csv")
v114 = {r["gene"]: r["cross_db_verdict"] for r in t114 if r["graph"] == "full_physical"}
check("STRING: S100A8/S100A9 alarmin enrichment replicates",
      v114.get("S100A8") == "concordant-enriched"
      and v114.get("S100A9") == "concordant-enriched")
check("STRING: TNFSF12 single-neighbour signal not reproduced (fragile)",
      v114.get("TNFSF12") == "discordant")
check("STRING: LYZ/CCL19/APOD nulls are cross-database concordant",
      v114.get("LYZ") == "concordant-null" and v114.get("CCL19") == "concordant-null"
      and v114.get("APOD") == "concordant-null")
t115 = load(TAB / "TableS115_space_proxy_demo.csv")
allrow = [r for r in t115 if r["slice"] == "ALL"][0]
check("space proxy: 2689 spots, keratin leakage 36.3%, myeloid spill 73.7%",
      allrow["n_spots"] == "2689" and allrow["keratin_leaky_nonker_pct"] == "36.3"
      and allrow["myeloid_in_nonimmune_pct"] == "73.7", str(allrow))
t112 = load(TAB / "TableS112_prisma_denominator.csv")
def stage_n(stage):
    return [r["n"] for r in t112 if r["stage"] == stage]
check("denominator flow: 16 registered -> 2 excluded -> 58 claims, 15 robust",
      stage_n("registry")[0] == "16" and stage_n("exclusion") == ["2"]
      and stage_n("claims") == ["58"]
      and stage_n("claim:robust") == ["15"],
      f"registry={stage_n('registry')} exclusion={stage_n('exclusion')} "
      f"claims={stage_n('claims')}")
for frag in ["CCC 0.41–0.59", "15/24 consistent", "36.3% keratin leakage"]:
    check(f"field manuscript quotes novelty anchors: {frag}", frag in text)
for frag in ["0.41/0.59", "36.3% of non-keratin spots are keratin-leaky", "reference-supports-myeloid-not-target"]:
    check(f"methods manuscript quotes novelty anchors: {frag}", frag in v15)
check("novelty figures present",
      all((ROOT / f"05_report/field_figures/{fn}").stat().st_size > 10000
          for fn in ("FigF12_prisma_denominator.png",
                     "FigF13_crosscohort_soup_mismatch.png")))
check("resource report present with versions",
      (ROOT / "05_report/final_review_2026-12-17/public_resource_check_v5.md").exists()
      and "v26.0" in (ROOT / "05_report/final_review_2026-12-17/public_resource_check_v5.md").read_text(encoding="utf-8"))

t116 = load(TAB / "TableS116_space_matched_disease.csv")
def row116(stratum):
    return [r for r in t116 if r["stratum"] == stratum][0]
r_all = row116("ALL")
check("space GSE206391: 38,264 spots, leaky 6.8%, 3 diseases x 2 statuses = 10 rows",
      len(t116) == 10 and r_all["n_spots"] == "38264"
      and r_all["keratin_leaky_nonker_pct"] == "6.8", str(r_all))
for strat, les, non in (("psoriasis", "98.4", "26.7"), ("LP", "95.8", "33.0"),
                        ("AD", "73.1", "54.2")):
    rl, rn = row116(f"{strat}|LESIONAL"), row116(f"{strat}|NON LESIONAL")
    check(f"space GSE206391: {strat} lesional myeloid gradient {les} -> {non}",
          rl["myeloid_in_nonimmune_pct"] == les and rn["myeloid_in_nonimmune_pct"] == non,
          f"{rl['myeloid_in_nonimmune_pct']}/{rn['myeloid_in_nonimmune_pct']}")
r_pso_l = row116("psoriasis|LESIONAL")
check("space GSE206391: lesional psoriasis keratin leaky 6.4%",
      r_pso_l["keratin_leaky_nonker_pct"] == "6.4",
      r_pso_l["keratin_leaky_nonker_pct"])
for frag in ["36.3% keratin leakage", "38,264 in-tissue spots", "1.4–12.6%"]:
    check(f"field manuscript quotes spatial validation: {frag}", frag in text)
for frag in ["98.4%, LP 95.8%, AD 73.1%", "38,264 in-tissue spots"]:
    check(f"methods manuscript quotes spatial validation: {frag}", frag in v15)

# ============ Q1-paradigm optimisation guards (2026-12-22, round 7) ========
t117 = load(TAB / "TableS117_benchmark_compliance.csv")
from collections import Counter as _C117
st117 = _C117(r["status"] for r in t117)
check("compliance table: 14 criteria, 11 met / 2 partial / 1 not assessed",
      len(t117) == 14 and st117.get("met") == 11 and st117.get("partial") == 2
      and st117.get("not_assessed") == 1, str(dict(st117)))
check("compliance table: criteria are unique",
      len({r["criterion_id"] for r in t117}) == 14)
check("manuscript has Methods 2.18 compliance subsection",
      "### 2.18 Benchmark-reporting compliance" in v15)
check("manuscript has Data and code availability section",
      "## 9. Data and code availability" in v15
      and "Code availability." in v15 and "Data availability." in v15)
check("manuscript cites TableS117 and the two benchmark-norm references",
      "TableS117" in v15 and "Cao Y" in v15 and "Cargnelli" in v15
      and "10.1093/bib/bbaf380" in v15 and "10.3389/fbinf.2026.1844838" in v15)
check("manuscript section 6 includes S100-S124",
      "S100–S124" in v15)
expl = ROOT / "05_report/interactive_benchmark_explorer.html"
check("interactive explorer present and self-contained-sized",
      expl.exists() and expl.stat().st_size > 20000
      and "__DATA__" not in expl.read_text(encoding="utf-8"))
pkg_expl = ROOT / "submissions/JIDInnovations/08_BenchmarkExplorer.html"
check("explorer copied into submission package", pkg_expl.exists()
      and pkg_expl.stat().st_size == expl.stat().st_size)
for frag in ["TableS117", "08_BenchmarkExplorer"]:
    check(f"package README mentions {frag}",
          frag in (ROOT / "submissions/JIDInnovations/00_README_submission_checklist.md").read_text(encoding="utf-8"))
check("package table list includes TableS117",
      "TableS117" in (ROOT / "submissions/JIDInnovations/06_TableList.md").read_text(encoding="utf-8"))

# ============ method-robustness guards (2026-12-22, round 8) =============
t118 = load(TAB / "TableS118_de_engine_sensitivity.csv")
e118 = {r["engine"]: r for r in t118 if r["celltype"] == "Keratinocyte"}
f118 = {r["engine"]: r for r in t118 if r["celltype"] == "Fibroblast"}
check("DE engine table: 3 engines x 2 cell types",
      len(t118) == 6 and set(e118) == {"DESeq2", "edgeR_QL", "limma_voom"})
check("DE engine: retention within 86-95% across engines",
      all(0.86 <= float(r["frac_still_sig"]) <= 0.95 for r in t118))
check("DE engine: DESeq2 matches TableS30 (86.7% / 89.8%)",
      round(100 * float(e118["DESeq2"]["frac_still_sig"]), 1) == 86.7
      and round(100 * float(f118["DESeq2"]["frac_still_sig"]), 1) == 89.8)
check("DE engine: edgeR/voom LFC rho quoted in manuscript",
      round(float(e118["edgeR_QL"]["rho_lfc_vs_deseq2_raw"]), 3) == 0.987
      and round(float(f118["limma_voom"]["rho_lfc_vs_deseq2_raw"]), 3) == 0.859)
check("DE engine: raw-significant count spans engines",
      len({e118[k]["n_sig_raw"] for k in e118}) == 3)
t119 = load(TAB / "TableS119_annotation_reference_concordance.csv")
ok119 = sum(1 for r in t119 if r["top1_is_expected"] == "TRUE")
check("annotation reference: 8/11 top-1 expected", len(t119) == 11 and ok119 == 8, str(ok119))
a119 = {r["celltype"]: r for r in t119}
check("annotation reference: expected lineages top-match",
      a119["Keratinocyte"]["hpa_top1"] == "suprabasal keratinocytes"
      and a119["Fibroblast"]["hpa_top1"] == "fibroblasts"
      and a119["Macrophage_DC"]["hpa_top1"] == "monocytes"
      and a119["B_cell"]["hpa_top1"] == "b-cells")
check("annotation reference: three rare labels are the non-expected ones",
      {r["celltype"] for r in t119 if r["top1_is_expected"] == "FALSE"}
      == {"Basophil", "Mast", "Neutrophil"})
check("manuscript 2.19/3.19 present with quoted numbers",
      "### 2.19 Engine- and reference-sensitivity checks" in v15
      and "### 3.19" in v15 and "86.4%" in v15 and "88.3%" in v15
      and "Eight of 11 coarse BP labels" in v15)
check("package table list has S118/S119",
      "TableS118" in (ROOT / "submissions/JIDInnovations/06_TableList.md").read_text(encoding="utf-8")
      and "TableS119" in (ROOT / "submissions/JIDInnovations/06_TableList.md").read_text(encoding="utf-8"))

inv = subprocess.run(
    [sys.executable, str(ROOT / "03_pipeline/verify_tables100_102_invariant.py")],
    capture_output=True, text=True)
check("TableS100 -> S102 exact recomputability (360/360 pairs)",
      inv.returncode == 0 and "mismatches: 0" in inv.stdout,
      (inv.stdout + inv.stderr).strip()[-200:])

# ============ v17 decision-operating-surface guards (2026-12-24) ==========
t120 = load(TAB / "TableS120_operating_surface_by_cohort.csv")
check("operating surface: 6 cohort x celltype triplets", len(t120) == 6)
o120 = {(r["cohort"], r["celltype"]): r for r in t120}
check("operating surface: BP fib sensitivity 0.3929 / discordance 0.6071",
      float(o120[("BP_pilot", "Fibroblast1")]["sensitivity_dual_vs_rawsig"]) == 0.3929
      and float(o120[("BP_pilot", "Fibroblast1")]["discordance_rate"]) == 0.6071)
check("operating surface: false erasure uniformly <= 0.0209",
      all(float(r["false_erasure_dual_vs_rawsig"]) <= 0.0209 for r in t120))
check("operating surface: AD fib denominator drift 0.1857",
      round(float(o120[("AD_GSE153760", "fibroblast")]["CCS_denominator_shift"]), 4) == 0.1857)
t120b = load(TAB / "TableS120b_power_calibration_surface.csv")
check("operating-surface axes: 8 power rows + 6 calibration rows",
      sum(1 for r in t120b if r["axis"] == "power") == 8
      and sum(1 for r in t120b if r["axis"] == "calibration_rho") == 6)
p79 = {(r["celltype"], r["design"]): r for r in t120b if r["axis"] == "power"}
check("power axis: 4+3 fib span 0.8462 and 5+8 fib span 0",
      round(float(p79[("Fibroblast", "4 BP vs 3 HC")]["span_retention"]), 4) == 0.8462
      and float(p79[("Fibroblast", "5 BP vs 8 HC")]["span_retention"]) == 0.0)
t121 = load(TAB / "TableS121_claim_decision_ledger.csv")
tc121 = Counter(r["decision_tier"] for r in t121)
check("claim ledger: 58 structured decision objects, four tiers 15/11/27/5",
      len(t121) == 58 and tc121.get("T1_validate_candidate") == 15
      and tc121.get("T2_hold_pending_orthogonal") == 11
      and tc121.get("T3_do_not_advance_as_stated") == 27
      and tc121.get("T4_undetermined_gate_not_runnable") == 5,
      str(dict(tc121)))
check("claim ledger: every row has a mandatory ceiling tag and applicability domain",
      all(r["evidence_ceiling_tag"] and r["applicability_domain"] for r in t121))
t122 = load(TAB / "TableS122_evidence_ceiling_registry.csv")
check("evidence-ceiling registry: 8 layers, each with can/cannot_support",
      len(t122) == 8 and all(r["can_support"] and r["cannot_support"] for r in t122))
check("manuscript has 2.20/3.20, Fifth discussion, TableS71 downgrade, Nakatsuka [32]",
      "### 2.20 Decision operating surface" in v15
      and "### 3.20 A power- and calibration-aware" in v15
      and "**Fifth, the gate has a predictable operating range" in v15
      and "constructive identities" in v15 and "40796563" in v15)
check("abstract <= 200 words and mentions decision operating surface",
      len(re.search(r"## Abstract\s*\n\s*\n(.*?)\n\s*\n\*\*Keywords", v15, re.S)
          .group(1).strip().split()) <= 200
      and "decision operating surface" in v15)
fig14 = ROOT / "05_report/field_figures/FigF14_decision_operating_surface.png"
check("FigF14 operating-surface figure present", fig14.exists() and fig14.stat().st_size > 50000)
pkg_tl = (ROOT / "submissions/JIDInnovations/06_TableList.md").read_text(encoding="utf-8")
check("package table list includes S120-S122",
      all(f"TableS{k}" in pkg_tl for k in ("120", "120b", "121", "122")))
check("Highlights uses 89.8% (no stale 90.8%)",
      "89.8%" in (ROOT / "submissions/JIDInnovations/03_Highlights.md").read_text(encoding="utf-8")
      and "90.8%" not in (ROOT / "submissions/JIDInnovations/03_Highlights.md").read_text(encoding="utf-8"))

# v18 top-journal logic-chain / narrative-refactor guards (no new data or algorithms)
abs_v18 = re.search(r"## Abstract\s*\n\s*\n(.*?)\n\s*\n\*\*Keywords", v15, re.S).group(1).strip()
hl_v18 = (ROOT / "submissions/JIDInnovations/03_Highlights.md").read_text(encoding="utf-8")
cl_v18 = (ROOT / "submissions/JIDInnovations/02_CoverLetter.md").read_text(encoding="utf-8")
check("v18: abstract leads with positive核心 proposition, names protocol, 15 candidates, <=200 words",
      len(abs_v18.split()) <= 200
      and abs_v18.startswith("Whether a cell-type-specific differential-expression verdict")
      and "decision-layer reporting protocol" in abs_v18
      and "15 corrector-consistent candidates" in abs_v18
      and "governed by cohort power and corrector calibration" in abs_v18)
check("v18: Introduction and Discussion specify named decision-layer reporting protocol",
      "**decision-layer reporting protocol**" in v15
      and "informed selection rather than caution alone" in v15
      and "**decision-layer reporting protocol**. Its specification is" in v15
      and "15 corrector-consistent candidates emerge from the 58 audited claims" in v15)
check("v18: Highlights/Cover Letter flipped to positive protocol主语",
      "decision-layer reporting protocol" in hl_v18
      and "Fibroblast marker verdicts flip" not in hl_v18
      and "positive, reusable decision-layer reporting protocol" in cl_v18
      and "governed by cohort power and corrector calibration" in cl_v18)
check("v18: companion manuscript Discussion leads with 15 positive candidates",
      "returns 15 corrector-consistent candidate claims" in
      (ROOT / "05_report/field_reanalysis_manuscript.md").read_text(encoding="utf-8"))

# v19: Introduction opens with the concrete two-corrector tension hook
check("v19: Introduction tension hook (same gene, same data, opposite corrector verdicts)",
      "Two recommended ambient-RNA correctors applied to the same public dataset reach opposite verdicts"
      in v15
      and "reduced-mode SoupX retains fibroblast S100A8 and S100A9" in v15
      and "DecontX erases them" in v15
      and (ROOT / "05_report/story_logic_chain_v19.md").exists())

# v20: clinical-first-principles translation layer (zero new data)
t123 = load(TAB / "TableS123_clinical_candidate_stratification.csv")
t124 = load(TAB / "TableS124_decision_layer_reporting_protocol_checklist.csv")
_s123 = Counter(r["clinical_stratum"].split("_", 1)[0] for r in t123)
check("v20: TableS123 resolves 15 T1 claims into 4 strata 2/6/3/4",
      len(t123) == 15
      and _s123.get("A") == 2 and _s123.get("B") == 6
      and _s123.get("C") == 3 and _s123.get("D") == 4,
      str(dict(_s123)))
check("v20: TableS123 stratum A is exactly CCL26 and TNC (BP fibroblast published HPA-consistent)",
      {r["claim_id"] for r in t123 if r["clinical_stratum"].startswith("A")}
      == {"C05", "C06"})
check("v20: TableS124 has 14 checklist items with arm applicability and evidence-ceiling column",
      len(t124) == 14
      and "arm_applicability" in t124[0]
      and "evidence_ceiling_if_unmet" in t124[0])
check("v20: FigF15 flowchart and clinical story report exist",
      (ROOT / "05_report/field_figures/FigF15_clinical_decision_flowchart.png").stat().st_size > 20000
      and (ROOT / "05_report/clinical_first_principles_story_v20.md").exists()
      and (ROOT / "05_report/顶刊套路检索报告_2026-12-29.md").stat().st_size > 20000)
check("v20: necessary-but-insufficient principle, clinical stratification and future agenda in manuscript",
      "necessary but insufficient condition for claiming cell-type-specific differential expression" in v15
      and "Clinical stratification of the 15 T1 claims" in v15
      and "Extending the surface to subtype-level and raw-matrix data requires external calibration truth" in v15
      and len(re.search(r"## Abstract\s*\n\s*\n(.*?)\n\s*\n\*\*Keywords", v15, re.S)
              .group(1).strip().split()) <= 200)
check("v20: manuscript and package carry Tables S123/S124 and FigF15",
      "TableS123" in v15 and "TableS124" in v15 and "FigF15" in v15
      and "TableS123_clinical_candidate_stratification.csv" in
      (ROOT / "submissions/JIDInnovations/06_TableList.md").read_text(encoding="utf-8")
      and "necessary but insufficient" in
      (ROOT / "submissions/JIDInnovations/02_CoverLetter.md").read_text(encoding="utf-8"))

print(f"checks passed: {len(oks)} | failed: {len(fails)}")
for n, d in fails:
    print(f"  FAIL  {n}  {d}")
if not fails:
    print("ALL MANUSCRIPT<->TABLE CONSISTENCY CHECKS PASS")
sys.exit(1 if fails else 0)
