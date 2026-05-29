"""v0.3 — Final tier table (locked v0.3; companion to the submitted manuscript).

Değişiklikler v0.2 → v0.3:
  - PDLIM7: Tier 1B promote YASAK; Tier 2 (no primary I9_CHD replication; sec endpoint supportive)
  - PECAM1: Tier 1B-borderline'dan Tier 2'ye düşürüldü (deCODE p=0.78, SuSiE no_coloc)
  - COL6A3: deCODE manuel fix sonrası status güncellenir
  - PDZK1: aynı (gene_status: structurally_complex_unresolved veya OK_no_pass post-fix)
  - C1S/C1R: locus-level (Tier 2 unresolved)
  - FES: Tier 1B with cluster flag
  - FURIN: Tier 3 cluster
  - SuSiE LD-FAIL → "supportive only", tier upgrade için kullanılmaz
"""
from __future__ import annotations

from pathlib import Path

import polars as pl
import yaml

ROOT = Path("/Users/apple/Desktop/gwas")
GENE_FDR = ROOT / "results/mr/phase2/cad_aragam2022_ukbppp_fdr_gene.tsv"
ABF = ROOT / "results/coloc/cad_coloc_summary.tsv"
SUSIE_V3 = ROOT / "results/coloc/susie/cad_coloc_susie_summary_fixed_v0.3.tsv"
DECODE_GENE = ROOT / "results/replication/decode/decode_replication_gene_level.tsv"
PQTL_PQTL = ROOT / "results/coloc/pqtl_pqtl_cluster_coloc.tsv"
FINNGEN = ROOT / "results/replication/finngen_replication.tsv"
PHASE4 = ROOT / "config/decision_overrides_phase4.yml"

OUT_TSV = ROOT / "results/prioritization/tier_table_DRAFT_v0.3.tsv"
OUT_MD = ROOT / "results/prioritization/tier_table_DRAFT_v0.3.md"
OUT_ACCOUNTING = ROOT / "results/prioritization/tier_accounting.tsv"


def main() -> int:
    fdr = pl.read_csv(GENE_FDR, separator="\t")
    abf = pl.read_csv(ABF, separator="\t").rename({
        "PP.H4": "abf_pph4", "H4_H3": "abf_h4h3", "decision": "abf_decision"
    })
    susie = pl.read_csv(SUSIE_V3, separator="\t").select([
        "gene", "decision_fixed", "ld_qc_status", "max_pair_PP.H4", "cs_pairs"
    ]).rename({"decision_fixed": "susie_decision", "max_pair_PP.H4": "susie_pph4"})
    pqtl_pqtl = pl.read_csv(PQTL_PQTL, separator="\t")
    finngen = pl.read_csv(FINNGEN, separator="\t", infer_schema_length=10000)
    phase4 = yaml.safe_load(PHASE4.read_text())

    decode_gene = None
    if DECODE_GENE.exists():
        decode_gene = pl.read_csv(DECODE_GENE, separator="\t").select([
            "gene", "decode_gene_status"
        ])

    tier_def = phase4["tier_definitions"]
    anchors = tier_def["Tier_1A_calibration_anchors"]["members"]
    canonical = tier_def["Tier_1A_canonical_non_novel"]["members"]
    underexplored = tier_def["Tier_1B_candidate"]["members_underexplored"]

    # FinnGen pivot
    fg_chd = finngen.filter((pl.col("endpoint") == "I9_CHD") & (pl.col("status") == "OK")).select(
        ["gene", "tier1B_pass", "p_finngen"]
    ).rename({"tier1B_pass": "fg_chd_pass", "p_finngen": "fg_chd_p"})

    df = fdr.join(abf.select(["gene", "abf_pph4", "abf_h4h3", "abf_decision", "PPH4_p12_1e-06"]),
                   on="gene", how="left")
    df = df.join(fg_chd, on="gene", how="left")
    df = df.join(susie, on="gene", how="left")
    if decode_gene is not None:
        df = df.join(decode_gene, on="gene", how="left")
    else:
        df = df.with_columns(pl.lit(None).alias("decode_gene_status"))

    # Cluster
    cluster_map = {}
    for r in pqtl_pqtl.iter_rows(named=True):
        for g in [r.get("g1", ""), r.get("g2", "")]:
            if g:
                cluster_map[g] = {"cluster": r["cluster"], "decision": r.get("decision", "?")}
    df = df.with_columns(
        pl.col("gene").map_elements(lambda g: cluster_map.get(g, {}).get("cluster", ""), return_dtype=pl.Utf8).alias("cluster"),
        pl.col("gene").map_elements(lambda g: cluster_map.get(g, {}).get("decision", ""), return_dtype=pl.Utf8).alias("cluster_decision"),
    )

    def assign_tier_v03(row: dict) -> str:
        gene = row["gene"]

        # Tier 1A anchors and canonical (immutable)
        if gene in anchors:
            return "Tier_1A_calibration_anchor"
        if gene in canonical:
            return "Tier_1A_canonical_non_novel"

        # Special-case: explicitly demoted/conflicted candidates per collaborator v0.3 review
        if gene == "PECAM1":
            # F=40 borderline + deCODE no_pass + SuSiE no_coloc → Tier 2 conflicted
            return "Tier_2_borderline_conflicted"
        if gene == "PDLIM7":
            # No primary I9_CHD FinnGen replication → Tier 2 secondary-supportive
            return "Tier_2_secondary_endpoint_supportive"
        if gene == "PDZK1":
            # No primary FinnGen replication + deCODE allele issue
            return "Tier_2_no_finngen_replication"

        # Cluster
        cluster_decision = row.get("cluster_decision", "")
        if gene in {"C1S", "C1R"} and cluster_decision == "shared_causal_likely":
            return "Tier_2_unresolved_locus_complement"
        if gene == "FURIN":
            return "Tier_3_strong_MR_no_coloc_15q26_cluster"

        # Tier 1B candidates
        if gene in underexplored:
            abf_pass = row.get("abf_decision", "") in ("strong", "very_strong")
            fg_pass = row.get("fg_chd_pass") == True
            if abf_pass and fg_pass:
                return "Tier_1B_candidate_underexplored"
            elif abf_pass and not fg_pass:
                return "Tier_2_no_finngen_replication"
            elif fg_pass and not abf_pass:
                return "Tier_2_no_coloc"

        # Default
        abf_pass = row.get("abf_decision", "") in ("strong", "very_strong")
        fg_pass = row.get("fg_chd_pass") == True
        q_val = row.get("q_bh_gene", 1.0) or 1.0
        if abf_pass and fg_pass:
            return "Tier_2_known_locus_minor_signal"
        if abf_pass:
            return "Tier_2_no_finngen_replication"
        if fg_pass:
            return "Tier_2_no_coloc"
        if q_val < 0.05:
            return "Tier_3_MR_only_q_lt_0.05"
        return "Tier_3_suggestive_q_ge_0.05"

    tier_col = []
    for r in df.iter_rows(named=True):
        tier_col.append(assign_tier_v03(r))
    df = df.with_columns(pl.Series("tier", tier_col))

    df.write_csv(OUT_TSV, separator="\t")

    # tier_accounting
    accounting_rows = [
        {"step": "panel_total_analytes", "n": 2866},
        {"step": "OK_status_analytes", "n": 1870},
        {"step": "duplicate_analytes_collapsed", "n": 12},
        {"step": "OK_status_uniprot_collapsed_genes", "n": len(fdr)},
        {"step": "gene_level_q_lt_0.05", "n": len(fdr.filter(pl.col("q_bh_gene") < 0.05))},
        {"step": "gene_level_q_ge_0.05_OK", "n": len(fdr.filter(pl.col("q_bh_gene") >= 0.05))},
        {"step": "gene_level_q_lt_0.10", "n": len(fdr.filter(pl.col("q_bh_gene") < 0.10))},
    ]
    counts = df.group_by("tier").len().sort("len", descending=True)
    for r in counts.iter_rows(named=True):
        accounting_rows.append({"step": f"tier_count_{r['tier']}", "n": r["len"]})
    accounting_rows.append({"step": "tier_total_check", "n": int(counts["len"].sum())})
    pl.DataFrame(accounting_rows).write_csv(OUT_ACCOUNTING, separator="\t")

    # Markdown
    md = []
    md.append("# Tier Table — v0.3 (locked; companion to the submitted manuscript)\n")
    md.append("> **Scope:** Locked v0.3 tier table; companion to the submitted manuscript.\n")
    md.append("**v0.2 → v0.3 değişiklikleri:**")
    md.append("- **PDLIM7:** Tier 1B'ye PROMOTE YOK; Tier 2 secondary-endpoint-supportive (primary I9_CHD FinnGen p=0.116, post-hoc promotion yok).")
    md.append("- **PECAM1:** Tier 1B-borderline'dan **Tier 2 borderline-conflicted**'a düşürüldü (F=40 + deCODE p=0.78 no PASS + SuSiE no_coloc).")
    md.append("- **PDZK1:** Tier 2 no_finngen_replication (no primary CHD replication; deCODE structurally complex variant).")
    md.append("- **COL6A3:** Tier 1B underexplored kalır; deCODE durumu manuel fix ile güncellenir (allele-orientation unresolved if structurally complex).")
    md.append("- **C1S/C1R:** Tier 2 unresolved complement locus (locus-level claim only).")
    md.append("- **FES:** Tier 1B with 15q26 cluster flag (FES* notation).")
    md.append("- **FURIN:** Tier 3 strong-MR/no-coloc 15q26 cluster.")
    md.append("- **SuSiE LD-FAIL (8 lokus):** explicitly *supportive only*; not used for tier upgrade per D6.")
    md.append("- **deCODE accounting:** gene-level (manuscript main) + aptamer-level (supp) ayrımı yapıldı.\n")
    md.append("**Tier 1B underexplored kapsamı v0.3:** 8 candidate (FES*, TGFB1, FN1, HYOU1, **TIMP2**, LMOD1, COL6A3, INHBC).")
    md.append("**Most-supported candidate:** TIMP2 (4-source convergent).\n")

    md.append("## Tier counts (v0.3)\n")
    md.append("| Tier | n |\n|------|---|")
    for r in counts.iter_rows(named=True):
        md.append(f"| {r['tier']} | {r['len']} |")
    md.append("")

    for tier_label, header in [
        ("Tier_1A_calibration_anchor", "## Tier 1A — Calibration anchors"),
        ("Tier_1A_canonical_non_novel", "## Tier 1A — Canonical non-novel loci"),
        ("Tier_1B_candidate_underexplored", "## Tier 1B — Underexplored candidate targets (deCODE + SuSiE entegre)"),
        ("Tier_2_borderline_conflicted", "## Tier 2 — Borderline / conflicted (PECAM1)"),
        ("Tier_2_secondary_endpoint_supportive", "## Tier 2 — Secondary-endpoint supportive (PDLIM7)"),
        ("Tier_2_no_finngen_replication", "## Tier 2 — No primary FinnGen I9_CHD replication"),
        ("Tier_2_unresolved_locus_complement", "## Tier 2 — Unresolved complement locus (12 C1S/C1R)"),
        ("Tier_3_strong_MR_no_coloc_15q26_cluster", "## Tier 3 — 15q26 FES/FURIN cluster non-coloc-pass member"),
    ]:
        sub = df.filter(pl.col("tier") == tier_label).sort("q_bh_gene")
        if len(sub) == 0:
            continue
        md.append(f"\n{header}\n")
        md.append("| Gene | OR (95% CI) | q | F | abf | susie | deCODE | FinnGen CHD p | Notes |")
        md.append("|------|-------------|---|---|-----|-------|--------|---------------|-------|")
        for r in sub.iter_rows(named=True):
            try:
                pph4 = f"{float(r['abf_pph4']):.3f}" if r.get('abf_pph4') is not None else "—"
            except (ValueError, TypeError):
                pph4 = "—"
            try:
                fg_p = f"{float(r['fg_chd_p']):.2e}" if r.get('fg_chd_p') is not None else "—"
            except (ValueError, TypeError):
                fg_p = "—"
            susie_d = r.get("susie_decision") or "not_run"
            decode_s = r.get("decode_gene_status") or "—"
            note = ""
            if r['gene'] == "FES":
                note = "15q26 cluster flag"
            elif r['gene'] in {"C1S","C1R"}:
                note = "locus-level claim only"
            elif r['gene'] == "FURIN":
                note = "15q26 cluster; strong MR no coloc"
            elif r['gene'] == "PECAM1":
                note = "F=40 borderline; deCODE no PASS; SuSiE no_coloc"
            elif r['gene'] == "TIMP2":
                note = "**most-supported (4-source convergent)**"
            md.append(
                f"| **{r['gene']}** | {r['OR']:.3f} ({r['OR_lci']:.3f}–{r['OR_uci']:.3f}) | "
                f"{r['q_bh_gene']:.2e} | {r['F_stat']:.0f} | {pph4} | {susie_d} | {decode_s} | {fg_p} | {note} |"
            )
    md.append("")
    md.append("## Story line\n")
    md.append("> *We do not maximize discovery count; we maximize interpretable and clinically credible target prioritization.*\n")
    md.append("**Underexplored Tier 1B candidate with the most complete evidence profile:** TIMP2 (across MR, coloc.abf, coloc.susie, FinnGen, deCODE cross-platform pQTL replication, and eQTLGen; therapeutic direction unresolved).")

    OUT_MD.write_text("\n".join(md))
    print(f"Yazıldı:\n  {OUT_TSV}\n  {OUT_MD}\n  {OUT_ACCOUNTING}")
    print()
    print("=== Tier counts v0.3 ===")
    print(counts)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
