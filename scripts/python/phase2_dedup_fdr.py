"""Phase 2A FDR — analyte-level + gene-level (UniProt collapsed).

D17 decision: report two levels for the same UniProt across different OIDs (analyte vs gene).

Outputs:
  - results/mr/phase2/cad_aragam2022_ukbppp_fdr_analyte.tsv
  - results/mr/phase2/cad_aragam2022_ukbppp_fdr_gene.tsv
  - results/mr/phase2/cad_aragam2022_ukbppp_shortlist_q10_gene_FROZEN.tsv  (Phase 3 coloc input)
  - results/mr/phase2/cad_aragam2022_ukbppp_shortlist_q05_gene_FROZEN.tsv
  - results/mr/phase2/cad_aragam2022_ukbppp_summary_v2.md

Frozen gene-level shortlist is the reference for the Phase 3 coloc input.
"""
from __future__ import annotations

import sys
from pathlib import Path

import polars as pl
import yaml

ROOT = Path("/Users/apple/Desktop/gwas")
RAW = ROOT / "results/mr/phase2/cad_aragam2022_ukbppp_proteome_raw.tsv"
SPECIAL = ROOT / "config/special_biology_flags.yml"
ANCHOR_PARAMS = ROOT / "config/analysis_params.yml"

OUT_ANALYTE = ROOT / "results/mr/phase2/cad_aragam2022_ukbppp_fdr_analyte.tsv"
OUT_GENE = ROOT / "results/mr/phase2/cad_aragam2022_ukbppp_fdr_gene.tsv"
OUT_GENE_Q10 = ROOT / "results/mr/phase2/cad_aragam2022_ukbppp_shortlist_q10_gene_FROZEN.tsv"
OUT_GENE_Q05 = ROOT / "results/mr/phase2/cad_aragam2022_ukbppp_shortlist_q05_gene_FROZEN.tsv"
OUT_MD = ROOT / "results/mr/phase2/cad_aragam2022_ukbppp_summary_v2.md"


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


def attach_flag(df: pl.DataFrame, flags: dict, anchors: dict) -> pl.DataFrame:
    flag_map = {gene: spec.get("flag", "") for gene, spec in flags.items()}
    anchor_set = set(anchors.keys())
    return df.with_columns(
        pl.col("gene").map_elements(lambda g: flag_map.get(g, ""), return_dtype=pl.Utf8).alias("special_biology_flag"),
        pl.col("gene").map_elements(
            lambda g: "validated_clinical_anchor" if g in anchor_set else "",
            return_dtype=pl.Utf8,
        ).alias("clinical_anchor_flag"),
    )


def main() -> int:
    df = pl.read_csv(RAW, separator="\t")
    print(f"Total rows: {len(df)}")
    ok = df.filter(pl.col("status") == "OK").with_columns(
        pl.col("wald_p").cast(pl.Float64),
        pl.col("OR").cast(pl.Float64),
        pl.col("OR_lci").cast(pl.Float64),
        pl.col("OR_uci").cast(pl.Float64),
        pl.col("F_stat").cast(pl.Float64),
        pl.col("wald_beta").cast(pl.Float64),
        pl.col("wald_se").cast(pl.Float64),
    )
    print(f"OK status (analyte-level n): {len(ok)}\n")

    flags = yaml.safe_load(SPECIAL.read_text())["special_biology_flags"]
    params = yaml.safe_load(ANCHOR_PARAMS.read_text())
    anchors = params.get("clinical_anchor_policy", {}).get("anchor_targets", {}) or {}

    # ── 1) Analyte-level FDR ──────────────────────────────────────────────────
    qs_analyte = bh_fdr(ok["wald_p"].to_list())
    analyte = ok.with_columns(pl.Series("q_bh_analyte", qs_analyte))
    analyte = attach_flag(analyte, flags, anchors).sort("q_bh_analyte")
    analyte.write_csv(OUT_ANALYTE, separator="\t")
    n_a05 = len(analyte.filter(pl.col("q_bh_analyte") < 0.05))
    n_a10 = len(analyte.filter(pl.col("q_bh_analyte") < 0.10))
    print(f"Analyte-level: n={len(analyte)}  q<0.05={n_a05}  q<0.10={n_a10}")

    # ── 2) Gene-level collapsed: min wald_p row for the same uniprot ─────────
    # Tiebreak: F_stat largest, then wald_p smallest
    gene_collapsed = (
        ok.sort(["uniprot", "wald_p", "F_stat"], descending=[False, False, True])
          .unique(subset=["uniprot"], keep="first", maintain_order=True)
    )
    print(f"Gene-level (UniProt-collapsed): n={len(gene_collapsed)} (analyte {len(ok)} → {len(ok)-len(gene_collapsed)} duplicate analyte collapsed)")

    qs_gene = bh_fdr(gene_collapsed["wald_p"].to_list())
    gene_df = gene_collapsed.with_columns(pl.Series("q_bh_gene", qs_gene))
    gene_df = attach_flag(gene_df, flags, anchors).sort("q_bh_gene")
    gene_df.write_csv(OUT_GENE, separator="\t")

    g05 = gene_df.filter(pl.col("q_bh_gene") < 0.05)
    g10 = gene_df.filter(pl.col("q_bh_gene") < 0.10)
    g05.write_csv(OUT_GENE_Q05, separator="\t")
    g10.write_csv(OUT_GENE_Q10, separator="\t")
    print(f"Gene-level: q<0.05={len(g05)}  q<0.10={len(g10)}")
    print(f"\n*** For the FROZEN coloc input: q<0.10 gene-level shortlist = {len(g10)} targets")
    print(f"    {OUT_GENE_Q10}\n")

    # ── 3) Cross-panel concordance — direction/magnitude within duplicate analytes ───
    multi_analyte_genes = (
        ok.group_by("uniprot").agg(pl.len().alias("n_analytes"), pl.col("gene").first())
          .filter(pl.col("n_analytes") > 1)
    )
    print(f"\nUniProt with cross-panel duplicate analytes: {len(multi_analyte_genes)}")
    print(multi_analyte_genes)

    # Concordance check: β direction agreement among analytes of the same gene
    concordance = []
    for row in multi_analyte_genes.iter_rows(named=True):
        u = row["uniprot"]
        sub = ok.filter(pl.col("uniprot") == u).select(["gene", "panel", "oid", "wald_beta", "wald_p", "OR"])
        signs = sub["wald_beta"].sign().to_list()
        all_same = len(set(signs)) == 1
        concordance.append({
            "uniprot": u, "gene": row["gene"], "n_analytes": row["n_analytes"],
            "all_same_direction": all_same,
            "min_p": float(sub["wald_p"].min()),
            "max_p": float(sub["wald_p"].max()),
            "OR_range": f"{float(sub['OR'].min()):.3f}–{float(sub['OR'].max()):.3f}",
        })
    conc_df = pl.DataFrame(concordance)
    conc_path = ROOT / "results/mr/phase2/cad_aragam2022_ukbppp_cross_panel_concordance.tsv"
    conc_df.write_csv(conc_path, separator="\t")
    print(f"\nCross-panel concordance → {conc_path}\n")
    print(conc_df)

    # ── 4) Summary markdown ───────────────────────────────────────────────────
    md = []
    md.append("# Phase 2A — Analyte-level + Gene-level FDR (DEDUP before Phase 3)\n")
    md.append(f"## Counts\n")
    md.append(f"- Total panel rows (raw output): {len(df)}")
    md.append(f"- OK status (testable analytes): {len(ok)}")
    md.append(f"- UniProt with cross-panel duplicate analytes: {len(multi_analyte_genes)}")
    md.append(f"- Gene-level (UniProt-collapsed): {len(gene_collapsed)}\n")
    md.append("## FDR results\n")
    md.append("| Level | n | q<0.05 | q<0.10 |")
    md.append("|--------|---|--------|--------|")
    md.append(f"| Analyte-level | {len(analyte)} | {n_a05} | {n_a10} |")
    md.append(f"| **Gene-level (FROZEN)** | **{len(gene_df)}** | **{len(g05)}** | **{len(g10)}** |")
    md.append("")
    md.append("## Cross-panel concordance (which proteins were measured on more than one panel)\n")
    md.append("| Gene | UniProt | n_analytes | Same direction? | min p | max p | OR range |")
    md.append("|------|---------|-----------:|:---------:|------:|------:|----------|")
    for r in conc_df.sort("min_p").iter_rows(named=True):
        md.append(
            f"| {r['gene']} | {r['uniprot']} | {r['n_analytes']} | {'✓' if r['all_same_direction'] else '✗'} | "
            f"{r['min_p']:.2e} | {r['max_p']:.2e} | {r['OR_range']} |"
        )
    md.append("")
    md.append(f"## Gene-level q<0.05 (n={len(g05)}, primary positive — frozen coloc input)\n")
    md.append("| Gene | UniProt | OID | OR (95% CI) | p | q | F | Aragam meta | Special flag | Anchor |")
    md.append("|------|---------|-----|-------------|---|---|---|-------------|--------------|--------|")
    for r in g05.iter_rows(named=True):
        md.append(
            f"| {r['gene']} | {r['uniprot']} | {r['oid']} | "
            f"{r['OR']:.3f} ({r['OR_lci']:.3f}–{r['OR_uci']:.3f}) | "
            f"{r['wald_p']:.2e} | {r['q_bh_gene']:.2e} | {r['F_stat']:.0f} | {r['aragam_meta']} | "
            f"{r['special_biology_flag']} | {r['clinical_anchor_flag']} |"
        )
    md.append("")
    md.append(f"## Suggestive: q<0.10 (additional with q≥0.05, n={len(g10) - len(g05)})\n")
    extra_g = g10.filter(pl.col("q_bh_gene") >= 0.05)
    if len(extra_g) == 0:
        md.append("_(none)_")
    else:
        md.append("| Gene | OR | p | q | Special flag | Anchor |")
        md.append("|------|------|---|---|--------------|--------|")
        for r in extra_g.iter_rows(named=True):
            md.append(
                f"| {r['gene']} | {r['OR']:.3f} | {r['wald_p']:.2e} | {r['q_bh_gene']:.2e} | "
                f"{r['special_biology_flag']} | {r['clinical_anchor_flag']} |"
            )
    md.append("")
    md.append("## Phase 3 preparation note\n")
    md.append(f"The coloc input uses the **gene-level FROZEN q<0.10 shortlist**:")
    md.append(f"  `{OUT_GENE_Q10.name}` ({len(g10)} targets)")
    md.append("For targets with cross-panel duplicate analytes, coloc is run on a single lead OID;")
    md.append("but in post-coloc reporting the Wald results from all panels are shown.")

    OUT_MD.write_text("\n".join(md))
    print(f"\nOutputs:")
    for p in [OUT_ANALYTE, OUT_GENE, OUT_GENE_Q10, OUT_GENE_Q05, conc_path, OUT_MD]:
        print(f"  {p}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
