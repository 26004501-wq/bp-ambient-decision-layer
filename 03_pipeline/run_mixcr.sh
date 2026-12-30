#!/usr/bin/env bash
# MiXCR shotgun TCR clonotype extraction from R2 fastq (no Cell Ranger needed)
set -e
JAVA="D:/tools/mixcr/jdk-17.0.21.1+2/bin/java.exe"
MIXCR_JAR="D:/tools/mixcr/mixcr.jar"
"$JAVA" -jar "$MIXCR_JAR" -v | head -2

FASTQ="D:/vdj_fastq"
OUT="D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project/04_results/vdj_mixcr"
mkdir -p "$OUT"
cd "$OUT"

for f in "$FASTQ"/*.fastq.gz; do
  base=$(basename "$f" .fastq.gz)
  if [ -f "${base}.clones.tsv" ]; then echo "SKIP ${base}"; continue; fi
  echo "=== processing ${base}"
  "$JAVA" -Xmx8g -jar "$MIXCR_JAR" analyze shotgun-tcr \
      --only-productive --assemble-clonotypes-by aaSeqCDR3 \
      -t 8 \
      -r "${base}.report" \
      "$f" "${base}"
done

# concatenate clonotype tables
python - <<'PYEOF'
import csv, glob, os
rows = []
for p in glob.glob("*.clones.tsv"):
    sample = os.path.basename(p).replace(".clones.tsv", "")
    with open(p, encoding="utf-8") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        for r in rd:
            aa = (r.get("aaSeqCDR3") or "").strip()
            if not aa:
                continue
            rows.append({"sample": sample, "aaSeqCDR3": aa,
                         "count": r.get("cloneCount", "0"),
                         "freq": r.get("cloneFraction", "0"),
                         "v": r.get("allVHitsWithScore", ""), "j": r.get("allJHitsWithScore", "")})
out = "all_clonotypes.tsv"
with open(out, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=["sample", "aaSeqCDR3", "count", "freq", "v", "j"])
    w.writeheader(); w.writerows(rows)
print("wrote", out, len(rows), "clonotypes")
PYEOF
echo "MIXCR PIPELINE DONE"
