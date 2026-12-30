import sys, csv

# Filter IgBlast outfmt-19 stream: keep only productive rows with non-empty cdr3_aa.
# Reads header from first line, writes filtered TSV to stdout.
wr = None
fieldnames = None
kept = 0
for line in sys.stdin:
    line = line.rstrip("\n")
    if not line:
        continue
    if fieldnames is None:
        fieldnames = line.split("\t")
        wr = csv.DictWriter(sys.stdout, fieldnames=fieldnames, delimiter="\t",
                            lineterminator="\n", extrasaction="ignore")
        wr.writeheader()
        continue
    parts = line.split("\t")
    if len(parts) != len(fieldnames):
        continue
    row = dict(zip(fieldnames, parts))
    aa = (row.get("cdr3_aa") or "").strip()
    prod = (row.get("productive") or "").lower()
    vcall = row.get("v_call") or ""
    if aa and prod in ("t", "true", "true_revcomp") and vcall.startswith("TR"):
        wr.writerow(row)
        kept += 1
print(f"kept {kept} productive CDR3 rows", file=sys.stderr)
