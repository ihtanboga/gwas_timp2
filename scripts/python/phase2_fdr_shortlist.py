"""After Phase 2A: BH-FDR + shortlist + special biology flag application.

Input: results/mr/phase2/cad_aragam2022_ukbppp_proteome_raw.tsv
Outputs:
  - cad_aragam2022_ukbppp_fdr.tsv         (BH q-values added)
  - cad_aragam2022_ukbppp_shortlist_q10.tsv  (q < 0.10, suggestive+)
  - cad_aragam2022_ukbppp_shortlist_q05.tsv  (q < 0.05, primary positive)
  - cad_aragam2022_ukbppp_summary.md      (summary report)
"""
from __future__ import annotations

import sys
from pathlib import Path

import polars as pl
import yaml

ROOT = Path("/Users/apple/Desktop/gwas")
RAW = ROOT / "results/mr/phase2/cad_aragam2022_ukbppp_proteome_raw.tsv"
FDR = ROOT / "results/mr/phase2/cad_aragam2022_ukbppp_fdr.tsv"
SH_Q10 = ROOT / "results/mr/phase2/cad_aragam2022_ukbppp_shortlist_q10.tsv"
SH_Q05 = ROOT / "results/mr/phase2/cad_aragam2022_ukbppp_shortlist_q05.tsv"
SUMMARY = ROOT / "results/mr/phase2/cad_aragam2022_ukbppp_summary.md"
SPECIAL = ROOT / "config/special_biology_flags.yml"


def bh_fdr(pvals: list[float]) -> list[float]:
    """Benjamini-Hochberg FDR. Returns q values in original order."""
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
    if not RAW.exists():
        print(f"ERROR: {RAW} not found", file=sys.stderr)
        return 1

    df = pl.read_csv(RAW, separator="\t")
    n_total = len(df)
    print(f"Total rows: {n_total}")

    ok = df.filter(pl.col("status") == "OK").with_columns(
        pl.col("wald_p").cast(pl.Float64),
        pl.col("OR").cast(pl.Float64),
        pl.col("F_stat").cast(pl.Float64),
    )
    print(f"OK status: {len(ok)}")

    # BH-FDR only over OK rows (testable universe)
    pvals = ok["wald_p"].to_list()
    qs = bh_fdr(pvals)
    ok = ok.with_columns(pl.Series("q_bh", qs))

    # Attach special biology flag
    flags = yaml.safe_load(SPECIAL.read_text())["special_biology_flags"]
    flag_map = {gene: spec.get("flag", "") for gene, spec in flags.items()}
    ok = ok.with_columns(
        pl.col("gene").map_elements(lambda g: flag_map.get(g, ""), return_dtype=pl.Utf8).alias("special_biology_flag"),
    )

    # FDR table (full OK rows, sorted by q)
    full = ok.sort("q_bh")
    full.write_csv(FDR, separator="\t")

    # Shortlist q<0.10 and q<0.05
    sh10 = full.filter(pl.col("q_bh") < 0.10)
    sh05 = full.filter(pl.col("q_bh") < 0.05)
    sh10.write_csv(SH_Q10, separator="\t")
    sh05.write_csv(SH_Q05, separator="\t")

    # Status breakdown
    status_counts = df.group_by("status").len().sort("len", descending=True)

    # Summary markdown
    md = []
    md.append("# Phase 2A — UKB-PPP cis-pQTL → Aragam 2022 CAD MR results")
    md.append("")
    md.append(f"**Total panel proteins:** {n_total}")
    md.append(f"**OK status (testable):** {len(ok)}")
    md.append(f"**Shortlist q<0.10:** {len(sh10)}")
    md.append(f"**Primary positive q<0.05:** {len(sh05)}")
    md.append("")
    md.append("## Status distribution")
    md.append("| status | n |")
    md.append("|--------|---|")
    for r in status_counts.iter_rows(named=True):
        md.append(f"| {r['status']} | {r['len']} |")
    md.append("")
    md.append("## Tier-relevant: q<0.05 primary positives")
    md.append("")
    md.append("| Gene | UniProt | Lead variant (GRCh37) | Wald β | OR (95% CI) | p | q | Aragam meta | F | Flag |")
    md.append("|------|---------|----------------------|--------|-------------|---|---|-------------|---|------|")
    for r in sh05.iter_rows(named=True):
        md.append(
            f"| {r['gene']} | {r['uniprot']} | {r['aragam_marker']} | {r['wald_beta']:+.3f} "
            f"| {r['OR']:.3f} ({r['OR_lci']:.3f}–{r['OR_uci']:.3f}) | {r['wald_p']:.2e} "
            f"| {r['q_bh']:.2e} | {r['aragam_meta']} | {r['F_stat']:.0f} "
            f"| {r['special_biology_flag']} |"
        )
    md.append("")
    md.append("## Suggestive: q<0.10 (additional rows with q>=0.05)")
    extra = sh10.filter(pl.col("q_bh") >= 0.05)
    if len(extra) == 0:
        md.append("_(none)_")
    else:
        md.append("| Gene | OR | p | q | Flag |")
        md.append("|------|------|---|---|------|")
        for r in extra.iter_rows(named=True):
            md.append(
                f"| {r['gene']} | {r['OR']:.3f} | {r['wald_p']:.2e} | {r['q_bh']:.2e} | {r['special_biology_flag']} |"
            )
    md.append("")
    md.append("## Targets with a special biology flag")
    flagged = full.filter(pl.col("special_biology_flag") != "")
    md.append("| Gene | Flag | OR | p | q |")
    md.append("|------|------|------|---|---|")
    for r in flagged.iter_rows(named=True):
        md.append(
            f"| {r['gene']} | {r['special_biology_flag']} | {r['OR']:.3f} | {r['wald_p']:.2e} | {r['q_bh']:.2e} |"
        )
    md.append("")
    md.append("## Output files")
    md.append(f"- `{FDR.relative_to(ROOT)}` (all OK results with FDR added)")
    md.append(f"- `{SH_Q10.relative_to(ROOT)}` (q<0.10 shortlist)")
    md.append(f"- `{SH_Q05.relative_to(ROOT)}` (q<0.05 primary positive)")
    md.append("")
    md.append("## Next steps")
    md.append("1. Coloc input prep for the q<0.10 shortlist (Phase 3): full locus UKB-PPP + Aragam ±1 Mb.")
    md.append("2. deCODE pQTL replication for all shortlisted targets.")
    md.append("3. FinnGen R12 I9_CHD lookup for all shortlisted targets (UKB-free replication).")
    md.append("4. eQTLGen + GTEx tissue-specific eQTL support.")
    md.append("5. Pathway-direction interpretation for targets with a special biology flag (IL6R/APOB/LDLR).")

    SUMMARY.write_text("\n".join(md))
    print(f"Written: {FDR}, {SH_Q10}, {SH_Q05}, {SUMMARY}")
    print()
    print(f"Shortlist q<0.10: {len(sh10)} targets")
    print(f"Primary positive q<0.05: {len(sh05)} targets")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
