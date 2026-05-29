"""Preliminary FDR + shortlist on a TSV snapshot.

Uses snapshot from results/mr/phase2/preliminary/. Does NOT touch production files.
Prints summary + writes preliminary_*_q05.tsv / _q10.tsv / _summary.md.
"""
from __future__ import annotations

import sys
from pathlib import Path

import polars as pl
import yaml

ROOT = Path("/Users/apple/Desktop/gwas")
PRE = ROOT / "results/mr/phase2/preliminary"
SPECIAL = ROOT / "config/special_biology_flags.yml"


def bh_fdr(pvals: list[float]) -> list[float]:
    n = len(pvals)
    indexed = sorted(enumerate(pvals), key=lambda x: x[1])
    qs = [0.0] * n
    prev = 1.0
    for rank, (orig_i, p) in enumerate(reversed(indexed), 1):
        actual_rank = n - rank + 1
        q = p * n / actual_rank
        prev = min(prev, q)
        qs[orig_i] = min(prev, 1.0)
    return qs


def main() -> int:
    snapshots = sorted(PRE.glob("snapshot_*.tsv"))
    if not snapshots:
        print("Snapshot not found.", file=sys.stderr); return 1
    raw = snapshots[-1]
    stamp = raw.stem.replace("snapshot_", "")
    print(f"Snapshot: {raw.name}\n")

    df = pl.read_csv(raw, separator="\t")
    print(f"Total rows: {len(df)}")
    ok = df.filter(pl.col("status") == "OK").with_columns(
        pl.col("wald_p").cast(pl.Float64),
        pl.col("OR").cast(pl.Float64),
        pl.col("OR_lci").cast(pl.Float64),
        pl.col("OR_uci").cast(pl.Float64),
        pl.col("F_stat").cast(pl.Float64),
        pl.col("wald_beta").cast(pl.Float64),
    )
    print(f"OK status: {len(ok)}")

    qs = bh_fdr(ok["wald_p"].to_list())
    ok = ok.with_columns(pl.Series("q_bh", qs))

    flags = yaml.safe_load(SPECIAL.read_text())["special_biology_flags"]
    flag_map = {gene: spec.get("flag", "") for gene, spec in flags.items()}
    ok = ok.with_columns(
        pl.col("gene").map_elements(lambda g: flag_map.get(g, ""), return_dtype=pl.Utf8).alias("special_biology_flag"),
    )
    full = ok.sort("q_bh")
    sh10 = full.filter(pl.col("q_bh") < 0.10)
    sh05 = full.filter(pl.col("q_bh") < 0.05)
    print(f"\nBH-FDR (n={len(ok)} tested)")
    print(f"  q < 0.05: {len(sh05)}")
    print(f"  q < 0.10: {len(sh10)}")

    out_fdr = PRE / f"preliminary_fdr_{stamp}.tsv"
    out_q10 = PRE / f"preliminary_shortlist_q10_{stamp}.tsv"
    out_q05 = PRE / f"preliminary_shortlist_q05_{stamp}.tsv"
    out_md = PRE / f"preliminary_summary_{stamp}.md"

    full.write_csv(out_fdr, separator="\t")
    sh10.write_csv(out_q10, separator="\t")
    sh05.write_csv(out_q05, separator="\t")

    md = []
    md.append(f"# Preliminary FDR ({stamp})\n")
    md.append(f"Snapshot: `{raw.name}`")
    md.append(f"Total rows: {len(df)}, OK: {len(ok)}\n")
    md.append("## Status distribution\n| status | n |\n|--------|---|")
    for r in df.group_by("status").len().sort("len", descending=True).iter_rows(named=True):
        md.append(f"| {r['status']} | {r['len']} |")
    md.append("")
    md.append(f"## Shortlist q<0.05 (primary positive, n={len(sh05)})\n")
    md.append("| Gene | UniProt | Lead variant (GRCh37) | OR (95% CI) | p | q | F | Aragam meta | Flag |")
    md.append("|------|---------|----------------------|-------------|---|---|---|-------------|------|")
    for r in sh05.iter_rows(named=True):
        md.append(
            f"| {r['gene']} | {r['uniprot']} | {r['aragam_marker']} | "
            f"{r['OR']:.3f} ({r['OR_lci']:.3f}–{r['OR_uci']:.3f}) | "
            f"{r['wald_p']:.2e} | {r['q_bh']:.2e} | {r['F_stat']:.0f} | {r['aragam_meta']} | {r['special_biology_flag']} |"
        )
    md.append("")
    md.append(f"## Suggestive q<0.10 (additional with q≥0.05)\n")
    extra = sh10.filter(pl.col("q_bh") >= 0.05)
    if len(extra) == 0:
        md.append("_(none)_")
    else:
        md.append("| Gene | OR | p | q | Flag |")
        md.append("|------|------|---|---|------|")
        for r in extra.iter_rows(named=True):
            md.append(f"| {r['gene']} | {r['OR']:.3f} | {r['wald_p']:.2e} | {r['q_bh']:.2e} | {r['special_biology_flag']} |")
    md.append("")
    md.append("## Targets with a special biology flag\n")
    flagged = full.filter(pl.col("special_biology_flag") != "")
    if len(flagged) > 0:
        md.append("| Gene | Flag | OR | p | q |")
        md.append("|------|------|------|---|---|")
        for r in flagged.iter_rows(named=True):
            md.append(f"| {r['gene']} | {r['special_biology_flag']} | {r['OR']:.3f} | {r['wald_p']:.2e} | {r['q_bh']:.2e} |")
    else:
        md.append("_(none — IL6R/APOB/LDLR may not have been processed up to this snapshot)_")
    md.append("")
    md.append(f"\n_Note: This is preliminary; the screen is at ~{1213}/{2862} ({100*1213/2862:.0f}%). When the full screen completes, the production FDR will run automatically._")
    out_md.write_text("\n".join(md))

    print(f"\nOutputs:")
    print(f"  {out_fdr}")
    print(f"  {out_q10}")
    print(f"  {out_q05}")
    print(f"  {out_md}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
