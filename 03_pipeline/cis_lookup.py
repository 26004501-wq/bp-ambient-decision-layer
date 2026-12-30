# P2a preliminary layer: cis-lookup of CCS gene regions in FinnGen R11 BP GWAS.
# For each of the 6 CCS key genes, extracts all variants within +/-500 kb of the
# gene body (GRCh38, NCBI RS_2026_11 coordinates) and reports the regional minimum
# p-value, lead variant and whether any signal reaches genome-wide significance.
# Output: TableS65_ccs_cis_lookup.csv
import gzip
from pathlib import Path

ROOT = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project")
SRC = ROOT / "02_public_data" / "finngen_R11_L12_PEMPHIGOID_BULL.gz"
TAB = ROOT / "05_report" / "tables"

# GRCh38 gene bodies (NCBI Gene, RS_2026_11)
GENES = {
    "S100A8": ("1", 153390032, 153422583),
    "S100A9": ("1", 153357853, 153361022),
    "CCL13": ("17", 34356479, 34358609),
    "CCL26": ("7", 75769523, 75791596),
    "TNC": ("9", 115019574, 115118156),
    "IFI27": ("14", 94105893, 94116689),
}
FLANK = 500_000

# per-gene extraction windows (merged where overlapping: S100A8/S100A9 same locus)
wins = []
for g, (c, st, sp) in GENES.items():
    wins.append((g, c, st - FLANK, sp + FLANK))
# merge S100A8/S100A9 windows
wins = [w for w in wins if w[0] not in ("S100A8",)]
for i, w in enumerate(wins):
    if w[0] == "S100A9":
        wins[i] = ("S100A8_S100A9", w[1], min(w[2], 153390032 - FLANK), max(w[3], 153422583 + FLANK))

best = {g: {"min_p": 1.0, "lead": None, "beta": None, "maf": None} for g, *_ in wins}
n_region = {g: 0 for g, *_ in wins}

say = print
say("streaming FinnGen R11 BP summary ...")
with gzip.open(SRC, "rt") as fh:
    header = fh.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(header)}
    for line in fh:
        f = line.rstrip("\n").split("\t")
        chrom = f[ix["#chrom"]].replace("chr", "")
        pos = int(f[ix["pos"]])
        ng = f[ix["nearest_genes"]]
        for g, c, w1, w2 in wins:
            # primary match: nearest_genes annotation; secondary: coordinate window
            in_region = (chrom == c and w1 <= pos <= w2)
            if (g in ng.split(",")) or in_region:
                try:
                    p = float(f[ix["pval"]])
                except ValueError:
                    continue
                n_region[g] += 1
                if p < best[g]["min_p"]:
                    best[g] = {"min_p": p, "lead": f[ix["rsids"]],
                               "beta": f[ix["beta"]], "maf": f[ix["af_alt"]]}
                break

rows = []
for g, (c, st, sp) in GENES.items():
    gkey = "S100A8_S100A9" if g in ("S100A8", "S100A9") else g
    b = best[gkey]
    rows.append({
        "gene": g, "chrom": c, "gene_start": st, "gene_stop": sp, "flank": FLANK,
        "n_variants_in_region": n_region[gkey],
        "regional_min_p": b["min_p"],
        "lead_rsid": b["lead"], "lead_beta": b["beta"], "lead_af_alt": b["maf"],
        "genome_wide_sig_5e8": bool(b["min_p"] < 5e-8),
        "suggestive_1e5": bool(b["min_p"] < 1e-5),
    })
import csv
with (TAB / "TableS65_ccs_cis_lookup.csv").open("w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)
for r in rows:
    say(f"{r['gene']}: n={r['n_variants_in_region']} min_p={r['regional_min_p']:.3e} "
        f"lead={r['lead_rsid']} GW_sig={r['genome_wide_sig_5e8']} suggestive={r['suggestive_1e5']}")
say("DONE")
