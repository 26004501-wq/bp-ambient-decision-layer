"""P1-4: direction-concordance check restricted to skin keratinocytes.
The bulk dataset GSE280619 profiles BP-IgG-treated keratinocytes; therefore only
keratinocyte pseudobulk DE can be meaningfully compared. Any comparison is
descriptive (hypothesis-consistent at most), never independent validation.
"""
import csv
from pathlib import Path
from scipy.stats import spearmanr

ROOT = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project")
TAB = ROOT / "05_report" / "tables"


def load_sc() -> dict:
    out = {}
    with (TAB / "TableS18_DE_raw_ker_fib.csv").open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r["celltype"] != "Keratinocyte1":
                continue
            try:
                lfc = float(r["log2FoldChange"])
            except (ValueError, TypeError):
                continue
            out[r["gene"]] = lfc
    return out


def load_bulk() -> dict:
    out = {}
    with (TAB / "TableS8_bulk_edgeR_DE.csv").open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            try:
                out[r["symbol"]] = float(r["logFC"])
            except (ValueError, TypeError, KeyError):
                continue
    return out


def main() -> None:
    sc, bulk = load_sc(), load_bulk()
    common = sorted(set(sc) & set(bulk))
    x = [sc[g] for g in common]
    y = [bulk[g] for g in common]
    rho, p = spearmanr(x, y)
    same = sum(1 for a, b in zip(x, y) if a * b > 0)
    strong_sc = [g for g in common if abs(sc[g]) > 1]
    strong_same = sum(1 for g in strong_sc if sc[g] * bulk[g] > 0)
    rows = [
        ("keratinocyte_genes_in_sc", len(sc)),
        ("bulk_genes", len(bulk)),
        ("overlap_genes", len(common)),
        ("spearman_rho", rho),
        ("spearman_p", p),
        ("same_direction_n", same),
        ("same_direction_fraction", same / len(common) if common else 0),
        ("sc_abs_lfc_gt1_n", len(strong_sc)),
        ("sc_abs_lfc_gt1_same_direction", strong_same),
        ("interpretation", "descriptive only; not independent validation"),
    ]
    with (TAB / "TableS40_bulk_keratinocyte_direction.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["metric", "value"])
        w.writerows(rows)
    for k, v in rows:
        print(f"{k}: {v}")


if __name__ == "__main__":
    main()
