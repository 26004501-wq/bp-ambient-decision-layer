#!/usr/bin/env bash
# IgBlast TCR pipeline: build germline dbs, convert fastq->fasta, run igblastn (AIRR), summarize
set -e
IG="D:/tools/igblast/ncbi-igblast-1.22.0"
IMG="D:/tools/igblast/imgt"
DB="D:/tools/igblast/db"
mkdir -p "$DB"

python - <<'PY'
import re
from pathlib import Path
IMG = Path("D:/tools/igblast/imgt")
DB = Path("D:/tools/igblast/db")

def clean(records):
    out = []
    for r in records:
        head, seq = r
        # IMGT header: ACC|GENE*allele|species|F|V-REGION|... -> keep GENE*allele
        parts = head.split("|")
        name = parts[1] if len(parts) > 1 else head
        out.append((name, seq))
    return out

def read_fasta(p):
    recs, head, seq = [], None, []
    for line in p.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith(">"):
            if head is not None:
                recs.append((head, "".join(seq)))
            head, seq = line[1:], []
        else:
            seq.append(line.strip())
    if head is not None:
        recs.append((head, "".join(seq)))
    return recs

def write_db(name, files):
    all_recs = []
    for f in files:
        p = IMG / f"{f}.fasta"
        if p.exists() and p.stat().st_size > 100:
            all_recs += clean(read_fasta(p))
    dst = DB / f"{name}.fasta"
    with dst.open("w") as fh:
        for h, s in all_recs:
            fh.write(f">{h}\n{s}\n")
    print("wrote", dst, len(all_recs), "seqs")
    return dst

write_db("TCRV", ["TRAV", "TRBV", "TRDV", "TRGV"])
write_db("TCRD", ["TRBD", "TRDD"])
write_db("TCRJ", ["TRAJ", "TRBJ", "TRDJ", "TRGJ"])
PY

for db in TCRV TCRD TCRJ; do
  "$IG/bin/makeblastdb.exe" -parse_seqids -dbtype nucl -in "$DB/${db}.fasta" -out "$DB/$db" > "$DB/${db}.mkdb.log" 2>&1
  echo "makeblastdb $db done"
done

FASTQDIR="D:/vdj_fastq"
OUT="D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project/04_results/igblast"
mkdir -p "$OUT"

# convert every complete fastq to fasta (R2 reads)
python - <<'PY'
import gzip
from pathlib import Path
src = Path("D:/vdj_fastq")
dst = Path("D:/tools/igblast/fasta")
dst.mkdir(exist_ok=True)
for f in sorted(src.glob("*.fastq.gz")):
    out = dst / (f.stem + ".fasta")
    if out.exists() and out.stat().st_size > 0:
        print("skip", out.name); continue
    n = 0
    with gzip.open(f, "rt") as fi, out.open("w") as fo:
        while True:
            name = fi.readline()
            if not name: break
            seq = fi.readline().strip()
            fi.readline(); fi.readline()
            fo.write(f">{n}\n{seq}\n")
            n += 1
    print("converted", f.name, n, "reads")
PY

for fa in "D:/tools/igblast/fasta"/*.fasta; do
  base=$(basename "$fa" .fasta)
  if [ -f "$OUT/${base}.airr.tsv" ]; then echo "SKIP ${base}"; continue; fi
  echo "=== igblastn ${base}"
  IGDATA="$IG" "$IG/bin/igblastn.exe" \
    -germline_db_V "$DB/TCRV" \
    -germline_db_D "$DB/TCRD" \
    -germline_db_J "$DB/TCRJ" \
    -auxiliary_data "$IG/optional_file/human_gl.aux" \
    -domain_system imgt -ig_seqtype TCR -organism human \
    -outfmt 19 -num_threads 8 \
    -query "$fa" -out "$OUT/${base}.airr.tsv" || echo "igblastn failed for ${base}"
done
echo "IGBLAST PIPELINE DONE"
