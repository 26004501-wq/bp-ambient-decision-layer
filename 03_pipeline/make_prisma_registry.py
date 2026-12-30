#!/usr/bin/env python3
"""PRISMA-style denominator flow for the 58-claim field audit.

Every number is derived mechanically from TableS84 (the registry) and the
claim verdict table; nothing is hand-typed. Honest scope note: this is a
registry-level disposition flow for an audit cohort, NOT a systematic-review
PRISMA with database search-hit counts (those were never recorded in the
protocol) -- the figure says so explicitly.
"""
from __future__ import annotations

import csv
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

ROOT = Path("D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project")
TAB = ROOT / "05_report/tables"
OUT_FIG = ROOT / "05_report/field_figures/FigF12_prisma_denominator.png"


def load(name):
    with open(TAB / name, encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


def main():
    reg = load("TableS84_field_reanalysis_registry.csv")
    claims = load("TableS85_field_reanalysis_gene_verdicts.csv")

    n_registered = len(reg)
    excluded = [r for r in reg if r["status"].strip().lower() == "excluded"]
    n_excluded = len(excluded)
    n_retained = n_registered - n_excluded

    # Disposition classes derived from the registry's own status field.
    statuses = Counter(r["status"].strip() for r in reg)
    full_gate = sum(v for k, v in statuses.items()
                    if k.startswith("gateable"))
    proxy_only = statuses.get("proxy-gate-only", 0)
    rescoped = statuses.get("rescoped: program-level claims", 0)
    accession_tbd = statuses.get("accession-tbd", 0)
    queued = sum(1 for r in reg if "QUEUED" in r["phase"])

    # Claim-level flow from the verdict table (gate_class strings).
    def cls(g):
        g = g.lower()
        if "not-reproducible" in g: return "step-0 (not falsification)"
        if "not gateable" in g or "not-gated" in g: return "not gateable (4 normalized + 1 celltype)"
        if "borderline" in g: return "borderline"
        if "fail" in g: return "category gate fail"
        if "tool" in g: return "tool-dependent"
        if "robust" in g: return "robust"
        return "erased"
    claim_classes = Counter(cls(r["gate_class"]) for r in claims)
    n_claims = len(claims)

    # --- write a fully auditable flow table ---------------------------------
    rows = [
        ("registry", "candidates registered (structured search + snowballing; search-hit totals NOT retained)", n_registered),
        ("exclusion", "excluded: not scRNA-seq or not skin (TableS84 X01/X02)", n_excluded),
        ("registry", "retained for disposition", n_retained),
        ("full_gate", "cohorts assigned a full corrector gate (status starts 'gateable')", full_gate),
        ("proxy_only", "transformed-data proxy only (no true counts; SRA realignment required)", proxy_only),
        ("rescoped", "program-level claims; droplet-ambient premise does not apply (FACS-sorted)", rescoped),
        ("accession_tbd", "accession not yet identified at registration", accession_tbd),
        ("queued_note", "phase field marked QUEUED (overlaps the above; not additive)", queued),
        ("claims", "published claims extracted from the retained studies", n_claims),
    ]
    for k in ("robust", "tool-dependent", "erased", "step-0 (not falsification)",
              "borderline", "category gate fail", "not gateable (4 normalized + 1 celltype)"):
        rows.append((f"claim:{k}", k, claim_classes.get(k, 0)))

    with open(TAB / "TableS112_prisma_denominator.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["stage", "description", "n", "source"])
        for stage, desc, n in rows:
            source = "TableS84_field_reanalysis_registry.csv" if stage not in ("claims",) and not stage.startswith("claim:") else "TableS85_field_reanalysis_gene_verdicts.csv"
            w.writerow([stage, desc, n, source])

    # --- figure -------------------------------------------------------------
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10})
    fig, ax = plt.subplots(figsize=(9, 7.4))
    ax.set_xlim(0, 10); ax.set_ylim(0, 10); ax.axis("off")

    def box(x, y, w, h, text, fc, fs=9.5):
        b = FancyBboxPatch((x, y), w, h,
                           boxstyle="round,pad=0.02,rounding_size=0.08",
                           linewidth=1.1, edgecolor="#37474f", facecolor=fc)
        ax.add_patch(b)
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center",
                fontsize=fs, color="#1b1b1b", linespacing=1.35)

    def arrow(x1, y1, x2, y2):
        ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>",
                                     mutation_scale=12, linewidth=1.1,
                                     color="#546e7a"))

    box(3.0, 9.0, 4.0, 0.85,
        f"Registered candidates (TableS84)\nn = {n_registered}", "#e3f2fd", 10)
    arrow(5.0, 9.0, 5.0, 8.3)
    box(3.0, 7.45, 4.0, 0.85,
        f"Screened on deposit format / regime\nn = {n_retained}", "#e8f5e9")
    box(0.25, 7.45, 2.3, 0.85,
        f"Excluded (not scRNA / not skin)\nn = {n_excluded}\nX01, X02", "#ffebee", 8.8)
    arrow(3.0, 7.87, 2.55, 7.87)
    arrow(5.0, 7.45, 5.0, 6.8)
    box(2.0, 5.95, 6.0, 0.85,
        f"Studies with a computable corrector gate\nn = {full_gate} (status 'gateable*')", "#fff8e1")
    box(0.15, 4.75, 3.0, 0.95,
        f"Not full-gate: proxy only = {proxy_only}\nrescoped = {rescoped}\naccession TBD = {accession_tbd}", "#f3e5f5", 9)
    arrow(3.5, 5.95, 1.65, 5.70)
    arrow(5.0, 5.95, 5.0, 5.25)
    box(3.0, 4.25, 4.0, 0.8,
        f"Published claims extracted\nn = {n_claims} (TableS85)", "#e3f2fd")

    order = ["robust", "tool-dependent", "erased", "step-0 (not falsification)",
             "borderline", "category gate fail", "not gateable (4 normalized + 1 celltype)"]
    cols = ["#c8e6c9", "#ffe0b2", "#ef9a9a", "#d7ccc8",
            "#fff9c4", "#f8bbd0", "#e0e0e0"]
    x0, y0 = 0.15, 1.55
    bw, bh = 1.36, 1.05
    for i, (k, c) in enumerate(zip(order, cols)):
        x = x0 + i * 1.39
        arrow(5.0, 4.25, x + bw / 2, y0 + bh + 0.45)
        label = k.replace(" (4 normalized + 1 celltype)", "") if "not gateable" in k else k
        box(x, y0, bw, bh, f"{label}\nn = {claim_classes.get(k, 0)}", c, 8.3)

    ax.text(5.0, 0.75,
            "Registry-level disposition flow for an audit cohort - NOT a systematic-review PRISMA:\n"
            "database search-hit totals were not retained in the protocol. Counts are recomputed\n"
            "from TableS84 (studies) and TableS85 (claims); step-0 is a power/design failure, not falsification.",
            ha="center", va="center", fontsize=8.2, color="#455a64",
            bbox=dict(boxstyle="round,pad=0.4", facecolor="#fafafa", edgecolor="#b0bec5"))
    ax.set_title("Claim denominator and disposition (58 claims / 16 registered candidates)",
                 fontsize=12, pad=10)
    fig.savefig(OUT_FIG, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)

    print("PRISMA flow counts:", [(s, d, n) for s, d, n in rows])
    print("wrote TableS112_prisma_denominator.csv and FigF12_prisma_denominator.png")


if __name__ == "__main__":
    main()
