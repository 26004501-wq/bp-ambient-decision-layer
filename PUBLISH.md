# One-command publication (author action required)

This directory is a clean, self-contained local git repository ready to push.
It was assembled from the 131-file SHA-256-verified deposit bundle (0.81 MB);
no private data, keys, emails or large binaries are included.

The GitHub connector in this session can read the account profile but lacks
repository-creation permission (HTTP 403 / `token authentication failed`), so
the public repository could **not** be created on the author's behalf and no URL
or DOI has been fabricated. Publish with your own GitHub credentials:

## 1. Create the empty public repository (web or CLI)

Go to https://github.com/new and create a **public** repository named
`bp-ambient-decision-layer` (no README / no licence / no .gitignore — this
directory already has them), OR:

```bash
gh repo create bp-ambient-decision-layer --public --source=. --remote=origin
```

## 2. Push this directory

```bash
cd reproducibility/public_repo_staging
git init -b main
git add -A
git commit -m "Deposit ambient-RNA decision-layer code and correctorCheck v0.1.0"
git remote add origin https://github.com/<YOUR_USER>/bp-ambient-decision-layer.git
git push -u origin main
```

## 3. Verify the published copy

```bash
sha256sum -c reproducibility/MANIFEST.sha256   # 131 OK, 0 FAILED
```

## 4. Then follow `reproducibility/DEPLOYMENT.md` §3–§4

1. Connect Zenodo (GitHub Settings → Integrations → Zenodo) to mint a DOI.
2. Backfill the 4 placeholders with the **real** URL + DOI:
   `reproducibility/CITATION.cff`, `reproducibility/.zenodo.json`,
   `reproducibility/README.md` §8, and `05_report/tables/TableS117_benchmark_compliance.csv`
   C10 (then mirror into `methods_manuscript.md` §9 and `07_DataAvailability.md`).
3. Re-run `05_report/check_manuscript_numbers.py` and `05_report/validate_outputs.py`
   and regenerate submission-package checksums.

---

**Status:** local repository staged and SHA-256 verified; publication and
placeholder backfill remain author-side (blocked by connector write permission).
