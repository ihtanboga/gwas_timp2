"""v0.3 — manuscript main tables (4 main + supp summary, CSV + Markdown)."""
from __future__ import annotations

from pathlib import Path

import polars as pl

ROOT = Path("/Users/apple/Desktop/gwas")
TBL_DIR = ROOT / "results/manuscript/tables"
TBL_DIR.mkdir(parents=True, exist_ok=True)

GENE_FDR = ROOT / "results/mr/phase2/cad_aragam2022_ukbppp_fdr_gene.tsv"
TIER = ROOT / "results/prioritization/tier_table_DRAFT_v0.3.tsv"
ABF = ROOT / "results/coloc/cad_coloc_summary.tsv"
SUSIE = ROOT / "results/coloc/susie/cad_coloc_susie_summary_fixed_v0.3.tsv"
DECODE_GENE = ROOT / "results/replication/decode/decode_replication_gene_level.tsv"
FINNGEN = ROOT / "results/replication/finngen_replication.tsv"
EQTLGEN = ROOT / "results/replication/eqtlgen_support.tsv"
PQTL_PQTL = ROOT / "results/coloc/pqtl_pqtl_cluster_coloc.tsv"


def to_csv_md(df: pl.DataFrame, name: str, title: str, footnote: str = ""):
    df.write_csv(TBL_DIR / f"{name}.csv")
    md = [f"# {title}\n"]
    md.append("| " + " | ".join(df.columns) + " |")
    md.append("|" + "|".join(["---"] * len(df.columns)) + "|")
    for r in df.iter_rows():
        cells = []
        for v in r:
            if v is None or v == "":
                cells.append("—")
            elif isinstance(v, float):
                if abs(v) < 1e-3 or abs(v) > 1e3:
                    cells.append(f"{v:.2e}")
                else:
                    cells.append(f"{v:.3f}")
            else:
                cells.append(str(v))
        md.append("| " + " | ".join(cells) + " |")
    if footnote:
        md.append(f"\n_{footnote}_")
    (TBL_DIR / f"{name}.md").write_text("\n".join(md))
    print(f"  saved: {name}.csv + .md ({len(df)} rows)")


def main():
    fdr = pl.read_csv(GENE_FDR, separator="\t")
    tier = pl.read_csv(TIER, separator="\t")
    abf = pl.read_csv(ABF, separator="\t")
    susie = pl.read_csv(SUSIE, separator="\t")
    decode_g = pl.read_csv(DECODE_GENE, separator="\t")
    finngen = pl.read_csv(FINNGEN, separator="\t", infer_schema_length=10000)
    eqtlgen = pl.read_csv(EQTLGEN, separator="\t", infer_schema_length=10000)
    pqtl = pl.read_csv(PQTL_PQTL, separator="\t")

    fg_chd = finngen.filter((pl.col("endpoint") == "I9_CHD") & (pl.col("status") == "OK"))\
        .select(["gene", "p_finngen", "tier1B_pass"])\
        .rename({"p_finngen": "finngen_chd_p", "tier1B_pass": "finngen_chd_pass"})

    print("Building manuscript tables (v0.3)...\n")

    # ─────────────────────────────────────────────────────────────────────
    # TABLE 1 — Calibration anchor recovery
    # ─────────────────────────────────────────────────────────────────────
    anchors = ["PCSK9", "LPA", "IL6R", "F2R", "ASGR1"]
    t1 = tier.filter(pl.col("gene").is_in(anchors))\
              .select(["gene", "uniprot", "OR", "OR_lci", "OR_uci", "q_bh_gene", "F_stat"])\
              .join(fg_chd, on="gene", how="left")\
              .join(decode_g, on="gene", how="left")\
              .with_columns([
                  pl.col("OR").map_elements(lambda x: f"{x:.3f}", return_dtype=pl.Utf8).alias("OR"),
                  (pl.col("OR_lci").map_elements(lambda x: f"{x:.3f}", return_dtype=pl.Utf8) + "–" +
                   pl.col("OR_uci").map_elements(lambda x: f"{x:.3f}", return_dtype=pl.Utf8)).alias("CI95"),
                  pl.col("q_bh_gene").map_elements(lambda x: f"{x:.2e}", return_dtype=pl.Utf8).alias("q_gene"),
                  pl.col("F_stat").map_elements(lambda x: f"{x:.0f}", return_dtype=pl.Utf8).alias("F"),
                  pl.col("finngen_chd_p").map_elements(
                      lambda x: f"{x:.2e}" if x is not None else "—", return_dtype=pl.Utf8
                  ).alias("FinnGen_CHD_p"),
                  pl.col("decode_gene_status").alias("deCODE_status"),
              ])
    drug_map = {"PCSK9": "alirocumab/evolocumab/inclisiran", "LPA": "pelacarsen",
                 "IL6R": "tocilizumab (shedding proxy)", "F2R": "vorapaxar",
                 "ASGR1": "clinical candidates"}
    t1 = t1.with_columns(
        pl.col("gene").map_elements(lambda g: drug_map.get(g, ""), return_dtype=pl.Utf8).alias("drug_example")
    ).select(["gene", "drug_example", "OR", "CI95", "q_gene", "F", "FinnGen_CHD_p", "deCODE_status"])
    # Order anchors by canonical sort
    t1_sorted = pl.concat([t1.filter(pl.col("gene") == g) for g in anchors])
    to_csv_md(t1_sorted, "Table_1_calibration_anchor_recovery",
               "Table 1. Calibration-anchor recovery (5 pre-specified positive controls; not counted as discovery)",
               "Calibration anchors validate pipeline harmonisation, exposure scaling and outcome alignment. "
               "IL6R direction is interpreted via the soluble-receptor proxy biology (rs2228145/Asp358Ala).")

    # ─────────────────────────────────────────────────────────────────────
    # TABLE 2 — Tier 1B candidates (8 underexplored + 1 borderline)
    # ─────────────────────────────────────────────────────────────────────
    underexplored = ["FES", "TGFB1", "FN1", "HYOU1", "TIMP2", "LMOD1", "COL6A3", "INHBC"]
    susie_pivot = susie.select(["gene", "decision_fixed"]).rename({"decision_fixed": "susie_decision"})
    eqtlgen_pivot = eqtlgen.filter(pl.col("status") == "OK")\
        .select(["gene", "eqtlgen_z_aligned", "eqtlgen_p"])
    t2_targets = underexplored + ["PECAM1"]
    t2 = tier.filter(pl.col("gene").is_in(t2_targets))\
              .select(["gene", "OR", "OR_lci", "OR_uci", "q_bh_gene", "F_stat",
                        "abf_pph4", "PPH4_p12_1e-06"])\
              .join(susie_pivot, on="gene", how="left")\
              .join(decode_g, on="gene", how="left")\
              .join(fg_chd.select(["gene", "finngen_chd_p"]), on="gene", how="left")\
              .join(eqtlgen_pivot, on="gene", how="left")\
              .with_columns([
                  pl.col("OR").map_elements(lambda x: f"{x:.3f}", return_dtype=pl.Utf8).alias("OR_str"),
                  (pl.col("OR_lci").map_elements(lambda x: f"{x:.3f}", return_dtype=pl.Utf8) + "–" +
                   pl.col("OR_uci").map_elements(lambda x: f"{x:.3f}", return_dtype=pl.Utf8)).alias("CI95"),
                  pl.col("q_bh_gene").map_elements(lambda x: f"{x:.2e}", return_dtype=pl.Utf8).alias("q_gene"),
                  pl.col("F_stat").map_elements(lambda x: f"{x:.0f}", return_dtype=pl.Utf8).alias("F"),
                  pl.col("abf_pph4").map_elements(
                      lambda x: f"{x:.3f}" if x is not None else "—", return_dtype=pl.Utf8
                  ).alias("abf_PP.H4"),
                  pl.col("PPH4_p12_1e-06").map_elements(
                      lambda x: f"{x:.3f}" if x is not None else "—", return_dtype=pl.Utf8
                  ).alias("abf_p12_1e-6"),
                  pl.col("susie_decision").fill_null("not_run").alias("susie"),
                  pl.col("decode_gene_status").fill_null("—").alias("deCODE"),
                  pl.col("finngen_chd_p").map_elements(
                      lambda x: f"{x:.2e}" if x is not None else "—", return_dtype=pl.Utf8
                  ).alias("FinnGen_CHD_p"),
                  pl.col("eqtlgen_z_aligned").map_elements(
                      lambda x: f"z={x:+.1f}" if x is not None else "—", return_dtype=pl.Utf8
                  ).alias("eQTLGen"),
              ]).select([
                  "gene", "OR_str", "CI95", "q_gene", "F",
                  "abf_PP.H4", "abf_p12_1e-6", "susie", "deCODE", "FinnGen_CHD_p", "eQTLGen"
              ]).rename({"OR_str": "OR"})
    t2_sorted = pl.concat([t2.filter(pl.col("gene") == g) for g in t2_targets])
    to_csv_md(t2_sorted, "Table_2_tier1B_candidates_evidence_matrix",
               "Table 2. Tier 1B candidate targets — multi-layer evidence matrix",
               "TIMP2 is the most-supported underexplored Tier 1B candidate. FES carries a 15q26 FES/FURIN cluster flag. "
               "PECAM1 (F=40 borderline) was demoted to Tier 2 borderline-conflicted after deCODE no-PASS and SuSiE no-coloc.")

    # ─────────────────────────────────────────────────────────────────────
    # TABLE 3 — Multi-protein same-locus clusters
    # ─────────────────────────────────────────────────────────────────────
    pq = pqtl.with_columns([
        pl.col("PP.H4").map_elements(lambda x: f"{x:.3f}" if x is not None else "—", return_dtype=pl.Utf8).alias("PP_H4"),
        pl.col("PP.H3").map_elements(lambda x: f"{x:.3f}" if x is not None else "—", return_dtype=pl.Utf8).alias("PP_H3"),
        pl.col("H4_H3").map_elements(lambda x: f"{x:.1f}" if x is not None else "—", return_dtype=pl.Utf8).alias("H4_H3_str"),
        pl.col("n_intersect").map_elements(lambda x: str(x) if x is not None else "—", return_dtype=pl.Utf8).alias("n_SNPs"),
    ]).select(["cluster", "g1", "g2", "n_SNPs", "PP_H4", "PP_H3", "H4_H3_str", "decision"])
    interp_map = {
        "shared_causal_likely": "locus-level claim only; no gene-level target",
        "distinct_causal_likely": "independent gene-level signals",
        "ambiguous": "multi-protein review required (SuSiE/conditional)",
    }
    pq = pq.with_columns(
        pl.col("decision").map_elements(lambda d: interp_map.get(d, ""), return_dtype=pl.Utf8).alias("interpretation")
    )
    to_csv_md(pq, "Table_3_multi_protein_cluster_coloc",
               "Table 3. Multi-protein same-locus pQTL-pQTL coloc",
               "Pairwise coloc between protein cis-pQTLs at multi-protein same-locus loci. "
               "Shared causal → locus-level claim only; distinct causal → independent gene-level signals.")

    # ─────────────────────────────────────────────────────────────────────
    # TABLE 4 — eQTLGen orthogonal mRNA support
    # ─────────────────────────────────────────────────────────────────────
    eq_ok = eqtlgen.filter(pl.col("status") == "OK")\
        .with_columns([
            pl.col("eqtlgen_z_aligned").map_elements(lambda x: f"{x:+.1f}", return_dtype=pl.Utf8).alias("z_aligned"),
            pl.col("eqtlgen_p").map_elements(lambda x: f"{x:.2e}", return_dtype=pl.Utf8).alias("p"),
            pl.col("eqtlgen_n").alias("n"),
            pl.col("same_direction_protein_mrna").map_elements(
                lambda x: "✓" if x else "✗ (post-translational?)", return_dtype=pl.Utf8
            ).alias("concordant"),
        ]).select(["gene", "z_aligned", "p", "n", "concordant", "interpretation"])
    to_csv_md(eq_ok, "Table_4_eQTLGen_mRNA_support",
               "Table 4. Orthogonal whole-blood mRNA support (eQTLGen Phase I, FDR<0.05)",
               "Concordant pQTL/mRNA direction supports transcriptional regulation of plasma protein abundance. "
               "Inverse direction at IL6R corroborates the soluble-receptor / shedding-proxy biology (Asp358Ala).")

    # ─────────────────────────────────────────────────────────────────────
    # SUPPLEMENTARY — Tier accounting
    # ─────────────────────────────────────────────────────────────────────
    accounting = pl.read_csv(ROOT / "results/prioritization/tier_accounting.tsv", separator="\t")
    to_csv_md(accounting, "Supp_Table_S1_tier_accounting",
               "Supplementary Table S1. Tier accounting reconciliation",
               "Total OK gene-level protein targets (1858) sum across tier counts, demonstrating accounting integrity.")

    # ─────────────────────────────────────────────────────────────────────
    # SUPPLEMENTARY — deCODE accounting
    # ─────────────────────────────────────────────────────────────────────
    de_acc = pl.read_csv(ROOT / "results/replication/decode/decode_replication_accounting.tsv", separator="\t")
    to_csv_md(de_acc, "Supp_Table_S7_decode_accounting",
               "Supplementary Table S7. deCODE Ferkingstad 2021 cross-platform replication accounting",
               "Gene-level (manuscript main) versus aptamer-level (supplementary detail) distinction; "
               "the manuscript main text uses gene-level counts.")

    print(f"\nAll tables saved to: {TBL_DIR}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
