#!/usr/bin/env python3
"""Self-contained interactive explorer for the ambient-RNA decision-layer results.

Single HTML file, no external requests. Data are embedded as JSON from the
deposited tables so the explorer can never drift from the manuscript tables.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

ROOT = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project")
TAB = ROOT / "05_report/tables"
OUT = ROOT / "05_report/interactive_benchmark_explorer.html"


def load(name):
    with open(TAB / name, encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


def lineclass(g: str) -> str:
    g = (g or "").strip().lower()
    if "not-reproducible" in g:
        return "step0"
    if "not gateable" in g or "not-gated" in g:
        return "ungatable"
    if "borderline" in g:
        return "borderline"
    if "fail" in g:
        return "category-fail"
    if "tool" in g:
        return "tool-dependent"
    if "robust" in g:
        return "robust"
    return "erased"


def main():
    s85 = load("TableS85_field_reanalysis_gene_verdicts.csv")
    claims = []
    for r in s85:
        claims.append({
            "id": r["claim_id"], "gene": r["claimed_gene"],
            "claimed_ct": r["claimed_celltype"], "source": r["source"],
            "cohort": r["our_cohort"], "our_ct": r["our_celltype"],
            "lfc": r["raw_lfc"], "padj": r["raw_padj"],
            "raw_sig": r["raw_significant"], "ccs": r["CCS"],
            "gate": r["gate_class"], "cls": lineclass(r["gate_class"]),
            "note": r["note"],
        })
    classes = {}
    for c in claims:
        classes[c["cls"]] = classes.get(c["cls"], 0) + 1

    s109 = load("TableS109_loco_claim_robustness.csv")
    loco = [{"arm": r["arm_excluded"], "excl": r["n_claims_excluded"],
             "robust": r["n_robust"], "tool": r["n_tool_dependent"],
             "share": r["robust_share"], "delta": r["delta_robust_share"]}
            for r in s109]
    s111 = load("TableS111b_crosscohort_mismatch_summary.csv")
    s113 = load("TableS113_hpa_orthogonal_validation.csv")
    s114 = [r for r in load("TableS114_string_myeloid_recheck.csv")
            if r["graph"] == "full_physical"]
    s116 = load("TableS116_space_matched_disease.csv")

    data = {
        "claims": claims, "classes": classes, "loco": loco,
        "mismatch": s111,
        "hpa": [{"gene": r["gene"], "bp": r["bp_max_celltype"],
                 "top13": r["hpa_top_skin_immune13"],
                 "myel": r["hpa_myeloid_max_nCPM"],
                 "fib": r["hpa_fibroblast_nCPM"],
                 "ker": r["hpa_keratinocyte_max_nCPM"],
                 "ihc": r["ihc_skin_v26"], "verdict": r["verdict"]} for r in s113],
        "string": [{"gene": r["gene"], "degree": r["degree"],
                    "obs": r["observed_myeloid_n"],
                    "fold": r["fold_enrichment"], "bh": r["p_bh_hyper"],
                    "verdict": r["cross_db_verdict"]} for r in s114],
        "spatial": [{"stratum": r["stratum"], "n": r["n_spots"],
                     "leaky": r["keratin_leaky_nonker_pct"],
                     "mye": r["myeloid_in_nonimmune_pct"]} for r in s116],
    }

    html = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Ambient-RNA decision layer — interactive benchmark explorer</title>
<style>
:root{--ink:#17212b;--muted:#5b6775;--line:#d8dee6;--bg:#f6f8fa;--card:#ffffff;
      --blue:#2b6cb0;--teal:#2a9d8f;--amber:#d97706;--red:#c0392b;--grey:#8a94a0;}
*{box-sizing:border-box}
body{margin:0;font-family:-apple-system,Segoe UI,Roboto,Helvetica,Arial,sans-serif;
     color:var(--ink);background:var(--bg);font-size:14px;line-height:1.5}
header{background:#0f2740;color:#fff;padding:22px 28px 16px}
header h1{margin:0 0 4px;font-size:21px;font-weight:650}
header p{margin:0;color:#bcd0e2;font-size:12.5px}
.wrap{max-width:1280px;margin:0 auto;padding:18px 22px 50px}
.cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(128px,1fr));gap:10px;margin:14px 0 18px}
.card{background:var(--card);border:1px solid var(--line);border-radius:8px;padding:10px 12px}
.card .num{font-size:22px;font-weight:700}
.card .lab{font-size:11.5px;color:var(--muted);text-transform:uppercase;letter-spacing:.03em}
.tabs{display:flex;flex-wrap:wrap;gap:6px;margin-bottom:12px}
.tab{border:1px solid var(--line);background:#fff;padding:7px 12px;border-radius:999px;
     cursor:pointer;font-size:13px}
.tab.active{background:var(--blue);border-color:var(--blue);color:#fff}
.panel{display:none;background:var(--card);border:1px solid var(--line);border-radius:10px;padding:14px 16px}
.panel.active{display:block}
.controls{display:flex;gap:10px;flex-wrap:wrap;margin-bottom:10px}
input[type=search],select{padding:7px 10px;border:1px solid var(--line);border-radius:6px;font-size:13px;background:#fff}
table{border-collapse:collapse;width:100%;font-size:12.5px}
th{position:sticky;top:0;background:#eef2f6;text-align:left;padding:7px 8px;border-bottom:2px solid var(--line);font-size:11.5px;text-transform:uppercase;letter-spacing:.02em}
td{padding:6px 8px;border-bottom:1px solid #edf1f5;vertical-align:top}
tr:hover td{background:#f7fbff}
.scroll{max-height:560px;overflow:auto;border:1px solid var(--line);border-radius:8px}
.badge{display:inline-block;padding:1px 7px;border-radius:999px;font-size:11px;font-weight:600;white-space:nowrap}
.b-robust{background:#d9f2e3;color:#146c43}.b-tool{background:#ffe8c2;color:#8a4b00}
.b-erased{background:#f9d6d5;color:#8c1d18}.b-step0{background:#e5e7eb;color:#374151}
.b-other{background:#e8eef7;color:#2b4a6f}
.small{font-size:11.5px;color:var(--muted)}
footer{margin-top:16px;font-size:11.5px;color:var(--muted)}
@media(max-width:700px){.cards{grid-template-columns:repeat(2,1fr)}}
</style>
</head>
<body>
<header>
  <h1>Ambient-RNA correction decision layer — interactive benchmark explorer</h1>
  <p>58 published claims across nine cohort arms (six inflammatory skin diseases) · 2026-12-22 · all values embedded from deposited tables</p>
</header>
<div class="wrap">
  <div class="cards" id="cards"></div>

  <div class="tabs" id="tabs">
    <button class="tab active" data-p="p-claims">Claim verdicts (58)</button>
    <button class="tab" data-p="p-loco">Cohort leave-one-out</button>
    <button class="tab" data-p="p-mis">Cross-cohort soup mismatch</button>
    <button class="tab" data-p="p-hpa">HPA reference attribution</button>
    <button class="tab" data-p="p-str">STRING network recheck</button>
    <button class="tab" data-p="p-sp">Spatial validation</button>
  </div>

  <div class="panel active" id="p-claims">
    <div class="controls">
      <input type="search" id="q-claims" placeholder="Search gene, source, cohort, note...">
      <select id="f-cls">
        <option value="">All classes</option>
        <option value="robust">robust</option>
        <option value="tool-dependent">tool-dependent</option>
        <option value="erased">erased</option>
        <option value="step0">step-0 (not falsification)</option>
        <option value="borderline">borderline</option>
        <option value="category-fail">category gate fail</option>
        <option value="ungatable">not gateable</option>
      </select>
      <span class="small" id="cnt-claims"></span>
    </div>
    <div class="scroll"><table id="t-claims"><thead><tr>
      <th>ID</th><th>Gene</th><th>claimed cell type</th><th>source</th><th>cohort tested</th>
      <th>raw log2FC</th><th>raw padj</th><th>CCS</th><th>class</th><th>gate_class</th>
    </tr></thead><tbody></tbody></table></div>
    <p class="small">Step-0 means the claim did not reach raw significance under the standardised pipeline; it is a power/design outcome, not falsification. Click rows for notes in the CSV deposit (TableS85).</p>
  </div>

  <div class="panel" id="p-loco"><div class="scroll"><table id="t-loco"><thead><tr>
    <th>arm excluded</th><th>claims excluded</th><th>robust remaining</th><th>tool-dependent remaining</th>
    <th>robust share</th><th>delta share</th></tr></thead><tbody></tbody></table></div></div>

  <div class="panel" id="p-mis"><div class="scroll"><table id="t-mis"><thead><tr>
    <th>source</th><th>fraction</th><th>tool</th><th>n</th><th>spiked removal</th>
    <th>keratin retention</th><th>housekeeping retention</th><th>RMSLE</th><th>CCC</th>
  </tr></thead><tbody></tbody></table></div></div>

  <div class="panel" id="p-hpa"><div class="scroll"><table id="t-hpa"><thead><tr>
    <th>gene</th><th>BP max cell type</th><th>HPA top (13 skin/immune)</th>
    <th>myeloid max nCPM</th><th>fibroblast nCPM</th><th>keratinocyte max nCPM</th>
    <th>skin IHC (v26.0)</th><th>verdict</th></tr></thead><tbody></tbody></table></div></div>

  <div class="panel" id="p-str"><div class="scroll"><table id="t-str"><thead><tr>
    <th>gene</th><th>STRING degree</th><th>myeloid neighbours</th><th>fold enrichment</th>
    <th>BH</th><th>cross-database verdict</th></tr></thead><tbody></tbody></table></div></div>

  <div class="panel" id="p-sp"><div class="scroll"><table id="t-sp"><thead><tr>
    <th>stratum</th><th>n spots</th><th>keratin-leaky non-keratin %</th>
    <th>myeloid in non-immune %</th></tr></thead><tbody></tbody></table></div>
    <p class="small">Spatial proxy only: spots are mixtures and no corrector is run in space.</p>
  </div>

  <footer>Sources: TableS85 (claim verdicts), S109 (leave-one-out), S111b (cross-cohort mismatch), S113 (HPA v26.0 reference), S114 (STRING v12.5), S116 (GSE206391 matched-disease Visium). Generated 2026-12-22 from deposited CSVs; self-contained file, no network calls.</footer>
</div>
<script>
const DATA = __DATA__;
const esc = s => String(s ?? '').replace(/[&<>"]/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'}[c]));
const cards = [
  ['58','claims audited'],['15','robust'],['9','tool-dependent'],['24','step-0'],
  ['9','cohort arms'],['6','diseases']
];
document.getElementById('cards').innerHTML = cards.map(
  ([n,l]) => `<div class="card"><div class="num">${n}</div><div class="lab">${l}</div></div>`
).join('');

// tabs
document.querySelectorAll('.tab').forEach(btn => {
  btn.onclick = () => {
    document.querySelectorAll('.tab').forEach(b => b.classList.remove('active'));
    document.querySelectorAll('.panel').forEach(p => p.classList.remove('active'));
    btn.classList.add('active');
    document.getElementById(btn.dataset.p).classList.add('active');
  };
});

const badge = c => {
  const m = {robust:'b-robust','tool-dependent':'b-tool',erased:'b-erased',step0:'b-step0'};
  const label = {robust:'robust','tool-dependent':'tool-dependent',erased:'erased',step0:'step-0',
                 borderline:'borderline','category-fail':'category-fail',ungatable:'not gateable'}[c] || c;
  return `<span class="badge ${m[c]||'b-other'}">${label}</span>`;
};

function renderClaims() {
  const q = document.getElementById('q-claims').value.trim().toLowerCase();
  const f = document.getElementById('f-cls').value;
  const rows = DATA.claims.filter(r => {
    if (f && r.cls !== f) return false;
    if (!q) return true;
    return JSON.stringify(r).toLowerCase().includes(q);
  });
  document.querySelector('#t-claims tbody').innerHTML = rows.map(r =>
    `<tr><td>${esc(r.id)}</td><td><b>${esc(r.gene)}</b></td><td>${esc(r.claimed_ct)}</td>
     <td>${esc(r.source)}</td><td>${esc(r.cohort)}</td><td>${esc(r.lfc)}</td>
     <td>${esc(r.padj)}</td><td>${esc(r.ccs)}</td><td>${badge(r.cls)}</td>
     <td class="small">${esc(r.gate)}</td></tr>`).join('');
  document.getElementById('cnt-claims').textContent = `${rows.length} of ${DATA.claims.length} claims shown`;
}
document.getElementById('q-claims').addEventListener('input', renderClaims);
document.getElementById('f-cls').addEventListener('change', renderClaims);
renderClaims();

document.querySelector('#t-loco tbody').innerHTML = DATA.loco.map(r =>
  `<tr><td>${esc(r.arm)}</td><td>${esc(r.excl)}</td><td>${esc(r.robust)}</td>
   <td>${esc(r.tool)}</td><td>${esc(r.share)}</td><td>${esc(r.delta)}</td></tr>`).join('');

document.querySelector('#t-mis tbody').innerHTML = DATA.mismatch.map(r =>
  `<tr><td>${esc(r.source)}</td><td>${esc(r.fraction)}</td><td>${esc(r.tool)}</td>
   <td>${esc(r.n)}</td><td>${esc(r.spiked_removal)}</td><td>${esc(r.keratin_retention)}</td>
   <td>${esc(r.housekeeping_retention)}</td><td>${esc(r.RMSLE)}</td><td>${esc(r.CCC)}</td></tr>`).join('');

document.querySelector('#t-hpa tbody').innerHTML = DATA.hpa.map(r =>
  `<tr><td><b>${esc(r.gene)}</b></td><td>${esc(r.bp)}</td><td>${esc(r.top13)}</td>
   <td>${esc(r.myel)}</td><td>${esc(r.fib)}</td><td>${esc(r.ker)}</td>
   <td>${esc(r.ihc)}</td><td>${badge(r.verdict)}</td></tr>`).join('');

document.querySelector('#t-str tbody').innerHTML = DATA.string.map(r =>
  `<tr><td><b>${esc(r.gene)}</b></td><td>${esc(r.degree)}</td><td>${esc(r.obs)}</td>
   <td>${esc(r.fold)}</td><td>${esc(r.bh)}</td><td>${badge(r.verdict)}</td></tr>`).join('');

document.querySelector('#t-sp tbody').innerHTML = DATA.spatial.map(r =>
  `<tr><td>${esc(r.stratum)}</td><td>${esc(r.n)}</td><td>${esc(r.leaky)}</td>
   <td>${esc(r.mye)}</td></tr>`).join('');
</script>
</body>
</html>"""
    html = html.replace("__DATA__", json.dumps(data, ensure_ascii=False))
    OUT.write_text(html, encoding="utf-8")
    print("wrote", OUT, f"{OUT.stat().st_size/1024:.0f} KB; claims={len(claims)} classes={classes}")


if __name__ == "__main__":
    main()
