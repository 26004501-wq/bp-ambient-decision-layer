#!/usr/bin/env bash
# unzip portable JDK + MiXCR
set -e
cd "D:/tools/mixcr"
ls -lh
python - <<'PY'
import zipfile, pathlib
for z in ["jdk17.zip", "mixcr.zip"]:
    p = pathlib.Path("D:/tools/mixcr") / z
    if not p.exists():
        print("missing", z); continue
    try:
        with zipfile.ZipFile(p) as zf:
            zf.extractall("D:/tools/mixcr")
        print("unzipped", z)
    except Exception as e:
        print("UNZIP FAIL", z, e)
PY
ls -d D:/tools/mixcr/*/
