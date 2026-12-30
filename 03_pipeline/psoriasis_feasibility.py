"""P1-1: feasibility audit for GSE162183 (psoriasis, 3 lesional + 3 control).
Streams the gzipped matrix instead of loading the dense table into memory.
Reports shape, sample composition and per-cell gene counts. This dataset has no
deposited cell-type labels and no 10x empty-droplet matrix, so it can support a
transferability AUDIT but not the primary cell-type-stratified DE benchmark.
"""
import csv
import gzip
from collections import Counter
from pathlib import Path

ROOT = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project")
SRC = ROOT / "02_public_data/GSE162183/GSE162183_Raw_gene_counts_matrix.tab.gz"
TAB = ROOT / "05_report/tables"


def main() -> None:
    with gzip.open(SRC, "rt", encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        cells = header[1:]
        groups = [c.split("_")[0] for c in cells]
        gcount = Counter(groups)
        n_genes = 0
        detected = Counter()
        for line in fh:
            n_genes += 1
            parts = line.rstrip("\n").split("\t")
            if len(parts) != len(header):
                continue
            vals = parts[1:]
            for j, v in enumerate(vals):
                if v not in ("0", "0.0", "", "NA"):
                    detected[j] += 1
    genes_per_cell = [detected[j] for j in range(len(cells))]
    genes_per_cell.sort()
    n = len(genes_per_cell)
    median = genes_per_cell[n // 2] if n else 0
    q1 = genes_per_cell[n // 4] if n else 0
    q3 = genes_per_cell[3 * n // 4] if n else 0
    rows = [
        ("accession", "GSE162183"),
        ("matrix_format", "dense gene x cell tab.gz (NOT 10x filtered/raw)"),
        ("n_genes", n_genes),
        ("n_cells", n),
        ("group_composition", "; ".join(f"{k}={v}" for k, v in sorted(gcount.items()))),
        ("median_genes_per_cell", median),
        ("q1_genes_per_cell", q1),
        ("q3_genes_per_cell", q3),
        ("cells_with_gt200_genes", sum(x > 200 for x in genes_per_cell)),
        ("cell_type_labels_deposited", "no"),
        ("empty_droplet_matrix_deposited", "no"),
        ("usable_for_primary_celltype_stratified_DE", "no"),
        ("usable_for_contamination_ranking_audit", "conditional: needs de novo clustering/annotation"),
    ]
    with (TAB / "TableS41_psoriasis_feasibility.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["metric", "value"])
        w.writerows(rows)
    for k, v in rows:
        print(f"{k}: {v}")


if __name__ == "__main__":
    main()
