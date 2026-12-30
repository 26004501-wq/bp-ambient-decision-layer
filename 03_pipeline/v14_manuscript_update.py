"""v14 manuscript update: add Q1-aligned metrics, Figure 5 and revised abstract.

Reads the v14 generated tables so every number in the added Results section is
derived from the analysis output rather than typed by hand.
"""
from pathlib import Path
import pandas as pd

ROOT = Path(r"D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project")
MAN = ROOT / "05_report/methods_manuscript.md"
TAB = ROOT / "05_report/tables"

t = MAN.read_text(encoding="utf-8")
s74 = pd.read_csv(TAB / "TableS74_q1_structural_metrics.csv")
s75 = pd.read_csv(TAB / "TableS75_q1_marker_specificity.csv")
s76 = pd.read_csv(TAB / "TableS76_q1_truth_error.csv")
s77 = pd.read_csv(TAB / "TableS77_q1_truth_panels.csv")
s78 = pd.read_csv(TAB / "TableS78_q1_runtime.csv")


def val(df, **kw):
    mask = True
    for k, v in kw.items():
        mask &= (df[k] == v)
    z = df[mask]
    if z.empty:
        raise SystemExit(f"missing row for {kw}")
    return float(z.iloc[0, -1])


def struct(metric, arm):
    return float(s74[(s74.metric == metric) & (s74.arm == arm)]["value"].iloc[0])


def spec(panel, arm, col="off_target_positive_fraction"):
    return float(s75[(s75.panel == panel) & (s75.arm == arm)][col].iloc[0])


def truth(tool, frac, col):
    return float(s76[(s76.tool == tool) & (s76["fraction"] == frac)][col].iloc[0])


def panel(tool, frac, col):
    return float(s77[(s77.tool == tool) & (s77["fraction"] == frac)][col].iloc[0])


def runtime(tool, frac=0.10):
    z = s78[(s78.tool == tool) & (s78["fraction"] == frac)]
    if z.empty:
        z = s78[s78.tool == tool]
    return float(z["seconds"].iloc[0])


# ---------------------------------------------------------------- abstract -
abstract = (
    "Ambient RNA contamination can create spurious differentially expressed genes in "
    "droplet-based single-cell RNA sequencing (scRNA-seq) of inflamed skin, yet its impact "
    "on biological conclusions is rarely quantified with uncertainty. We reanalysed a public "
    "bullous pemphigoid cohort (33 libraries, 95,463 cells), comparing raw with DecontX-"
    "corrected pseudobulk differential expression and adding reduced-mode SoupX and gene-"
    "specific scCDC arms, sample-level resampling, a synthetic spike-in truth standard, and "
    "psoriasis and atopic-dermatitis audits. Doublet-detector overlap was 9% of the union. "
    "Fibroblast significance retention rose from 36.7% (7 libraries) to 90.8% (13), tracking "
    "power rather than cell type; effect-size concordance exceeded 0.97. Gene verdicts "
    "depended on the corrector: SoupX retained fibroblast S100A8/S100A9 that DecontX erased "
    "even after contamination fractions were matched. The Corrector Concordance Score "
    "formalised this dependence with bootstrap intervals across three diseases. Neither "
    "corrector invented counts or degraded cell identity, but marker rankings diverged and "
    "local k-NN overlap fell to 0.857-0.911 despite improved silhouette. Spike-in recovery "
    "was 97.1%/89.5% at 5%/10% but 50.1% at 20%; a three-tool per-cell truth benchmark "
    "quantified estimation error and cross-lineage marker leakage. Inflamed-skin scRNA-seq "
    "should report cell-type-stratified contamination, corrector concordance with confidence "
    "intervals, count integrity, structural preservation and cohort power; candidate markers "
    "should pass a corrector-consistency gate before validation."
)
lines = t.splitlines()
assert lines[8].startswith("## Abstract"), lines[8][:40]
lines[10] = abstract
assert len(abstract.split()) <= 200, f"abstract has {len(abstract.split())} words"
t = "\n".join(lines) + "\n"
print("abstract words:", len(abstract.split()))

# ----------------------------------------------------------------- §2.15 --
anchor = "\n---\n\n## 3. Results"
assert t.count(anchor) == 1
methods_add = """
### 2.15 Q1-aligned truth-error and structural benchmarks

To align with cross-tool benchmarks [16,20,21], the synthetic spike-in standard was extended from a single-tool mean summary to a three-tool per-cell error analysis. DecontX, reduced-mode SoupX and scCDC were applied to the identical 0/5/10/20% spiked matrices (§2.7), with each target cell receiving a jittered fraction drawn from U(0.5, 1.5) × the nominal level so that cell-to-cell truth variation is non-zero; for each tool, the change in its estimated contamination from its own unspiked run was compared with the realised added fraction. We report root-mean-square log error (RMSLE), symmetric mean absolute percentage error (sMAPE), median absolute error, Kendall τ, R² and the concordance correlation coefficient, together with control-panel recovery and runtime (TablesS76–S78). Because no allele-specific or cross-species truth exists for this cohort, these are relative-error metrics against the added fraction, not absolute contamination truth.

On the identical 36,191-cell pilot used for TablesS67–S69, we additionally computed average silhouette width, 30-nearest-neighbour label purity and overlap of the corrected neighbourhood with the raw neighbourhood on a stratified 4,999-cell subsample (2,000 highly variable genes, 30 principal components). Cross-lineage marker leakage was quantified as the fraction of cells outside a target lineage with at least one count in its canonical marker panel (keratin KRT1/KRT5/KRT10/KRT14/KRT6A/KRT16; immune PTPRC/CD3D/LYZ; fibroblast COL1A1/COL1A2/DPT/PDGFRA; endothelial PECAM1/VWF/CDH5) before and after correction (TablesS74/S75). These metrics distinguish improvement in broad separation from distortion of local topology and from removal of stray lineage markers.
"""
t = t.replace(anchor, methods_add + anchor)

# ----------------------------------------------------------------- §3.15 --
anchor = "\n---\n\n## 4. Discussion"
assert t.count(anchor) == 1
rms = {x: truth(x, 0.10, "RMSLE") for x in ("DecontX", "SoupX", "scCDC")}
ccc = {x: truth(x, 0.10, "CCC") for x in ("DecontX", "SoupX", "scCDC")}
res_add = f"""
### 3.15 Q1-aligned truth error, structure and marker specificity

The three-tool truth benchmark reproduced the protocol dependence while adding quantitative error magnitudes. At the 10% spike level, per-cell RMSLE was {rms['DecontX']:.3f} (DecontX), {rms['SoupX']:.3f} (SoupX) and {rms['scCDC']:.3f} (scCDC), with concordance correlations of {ccc['DecontX']:.2f}, {ccc['SoupX']:.2f} and {ccc['scCDC']:.2f} against the known added fraction (TableS76); the ranking of cells was therefore more reproducible than the absolute amount subtracted. At 20%, keratin-read removal from fibroblasts was {100*panel('DecontX',0.20,'keratin_removal_fraction'):.1f}% (DecontX), {100*panel('SoupX',0.20,'keratin_removal_fraction'):.1f}% (SoupX) and {100*panel('scCDC',0.20,'keratin_removal_fraction'):.1f}% (scCDC), while housekeeping retention remained {100*panel('DecontX',0.20,'housekeeping_retention'):.1f}%/{100*panel('SoupX',0.20,'housekeeping_retention'):.1f}%/{100*panel('scCDC',0.20,'housekeeping_retention'):.1f}% (TableS77). Median runtime on one machine was {runtime('DecontX'):.0f}, {runtime('SoupX'):.0f} and {runtime('scCDC'):.0f} seconds at the 10% level (TableS78).

Structural metrics showed the trade-off that a marker-only or DE-only benchmark can miss. Correction increased mean silhouette width from {struct('average_silhouette_width','raw'):.3f} (raw) to {struct('average_silhouette_width','DecontX'):.3f} (DecontX) and {struct('average_silhouette_width','SoupX'):.3f} (SoupX), and neighbour purity from {struct('neighbour_purity','raw'):.3f} to {struct('neighbour_purity','DecontX'):.3f}/{struct('neighbour_purity','SoupX'):.3f}; but 30-NN overlap with the raw neighbourhood fell to {struct('knn30_overlap_with_raw','DecontX'):.3f} and {struct('knn30_overlap_with_raw','SoupX'):.3f} (TableS74). Broader clusters therefore became cleaner at the cost of local topology, consistent with the genotype-truth literature [16,20].

Marker leakage decreased in a panel-specific way: off-target keratin positivity fell from {100*spec('keratin','raw'):.1f}% to {100*spec('keratin','DecontX'):.1f}% (DecontX) and {100*spec('keratin','SoupX'):.1f}% (SoupX), immune from {100*spec('immune','raw'):.1f}% to {100*spec('immune','DecontX'):.1f}%/{100*spec('immune','SoupX'):.1f}%, and fibroblast from {100*spec('fibroblast','raw'):.1f}% to {100*spec('fibroblast','DecontX'):.1f}%/{100*spec('fibroblast','SoupX'):.1f}%; endothelial markers changed little ({100*spec('endothelial','raw'):.1f}% to {100*spec('endothelial','DecontX'):.1f}%/{100*spec('endothelial','SoupX'):.1f}%; TableS75). SoupX reduced the *breadth* of keratin leakage more than DecontX (percentage of positive off-target cells), whereas DecontX reduced the *burden* far more (mean off-target keratin counts {spec('keratin','DecontX','off_target_mean_counts'):.2f} versus {spec('keratin','SoupX','off_target_mean_counts'):.2f} per cell). Breadth and burden are distinct failure modes and should be reported separately; Fig. 5 summarises all four readouts.
"""
t = t.replace(anchor, res_add + anchor)

# ------------------------------------------------- cross-references to Fig 6 -
for old, new in [
    ("essentially untouched.",
     "essentially untouched (Fig. 6a,b)."),
    ("in every disease examined.",
     "in every disease examined (Fig. 6c,d)."),
]:
    if t.count(old) == 1:
        t = t.replace(old, new)

# ------------------------------------------------------------- discussion --
disc_anchor = "\n### Potential applications in dermatology research"
assert t.count(disc_anchor) == 1
disc_add = """
**From tool accuracy to decision reliability.** The new structure and truth metrics sharpen this distinction. Higher silhouette and lower cross-lineage marker positivity after correction are the same improvements reported for genotype-truth benchmarks [16,20,21]; the concurrent fall in local k-NN overlap is the expected cost of aggressive subtraction and is invisible in DE-only audits. No single tool dominated: DecontX reduced off-target count burden most, SoupX preserved local neighbours better, and scCDC acted only on detected contamination-causing genes. This is why the clinically relevant output is not a winning tool but a decision rule: report which verdicts survive the tools that are applicable to the data at hand, attach uncertainty, and state which structural metric was sacrificed. Our benchmark supplies that rule for coarse inflammatory-skin cell types; it cannot certify subtype-level or allele-specific claims.
"""
t = t.replace(disc_anchor, disc_add + disc_anchor)

# limitations add item xv before final paragraph
lim_anchor = "Despite these constraints, the workflow is fully reproducible"
assert t.count(lim_anchor) == 1
lim_add = ("(xv) The per-cell truth error compares the *change* in each tool's estimate with the "
           "known added fraction after subtracting that tool's own unspiked estimate; it is not "
           "a measure of absolute contamination, and the truth standard covers one keratin→"
           "fibroblast and one immune→keratinocyte direction. Runtime was measured on a single "
           "Windows workstation and is indicative, not a cross-platform benchmark; sequencing-"
           "depth dilution and subtype-level truth were not performed. ")
t = t.replace(lim_anchor, lim_add + lim_anchor)

# ---------------------------------------------------------------- Fig legend
leg_anchor = "\n## 8. Supplementary material"
assert t.count(leg_anchor) == 1
fig5 = """
**Figure 5. Q1-aligned truth-error, structure and specificity metrics.** **(a)** Per-cell RMSLE of the change in estimated contamination against the known added fraction at 5/10/20% spike-in for DecontX, reduced-mode SoupX and scCDC (TableS76). **(b)** Structure on 4,999 cells: silhouette width, 30-NN purity and overlap with the raw neighbourhood (TableS74); broad separation improves while local overlap falls. **(c)** Off-target positivity of keratin, immune, fibroblast and endothelial marker panels before and after correction (TableS75). **(d)** At 20% spike-in, removal of spiked keratin and immune reads and retention of housekeeping counts by each tool (TableS77). Values are descriptive; truth is the added fraction, with each tool's own unspiked estimate subtracted.
"""
fig6 = (
    "\n**Figure 6. Programme-level stability and cross-disease decision structure.** "
    "**(a)** Spearman correlation of raw-versus-corrected activity effects for MSigDB Hallmark "
    "and C3 TF-target sets in keratinocytes and fibroblasts (TablesS55/S56). "
    "**(b)** Top-quartile retention and top-10 Jaccard of the same activity sets. "
    "**(c)** Mean Corrector Concordance Score with gene-bootstrap 95% intervals by cohort and "
    "cell type (TableS70); low-power dermal contrasts have wider intervals. "
    "**(d)** Fraction of raw-significant genes classified as robust, tool-specific or erased "
    "in each cohort (TableS60); the dermal-versus-epidermal contrast recurs across diseases."
)
t = t.replace(leg_anchor, fig5 + fig6 + leg_anchor)
t = t.replace("Figures 1–5 and routine-sized tables", "Figures 1–6 and routine-sized tables")

# clean duplicated separators from the format restructure
t = t.replace("\n---\n\n---\n\n## 5. References", "\n---\n\n## 5. References")

MAN.write_text(t, encoding="utf-8")
print("v14 manuscript update applied; words =", len(t.split()))
