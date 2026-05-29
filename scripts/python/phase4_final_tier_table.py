"""Phase 4F: Final Tier 1A/1B/2/3 table (DRAFT, before coloc.susie/deCODE).

Combines: gene-level FDR + coloc.abf + pQTL-pQTL cluster + FinnGen replication
+ clinical anchor + special biology flags.
Tier rules: config/decision_overrides_phase4.yml.
"""
from __future__ import annotations

from pathlib import Path

import polars as pl
import yaml

ROOT = Path("/Users/apple/Desktop/gwas")
GENE_FDR = ROOT / "results/mr/phase2/cad_aragam2022_ukbppp_fdr_gene.tsv"
ABF = ROOT / "results/coloc/cad_coloc_summary.tsv"
PQTL_PQTL = ROOT / "results/coloc/pqtl_pqtl_cluster_coloc.tsv"
FINNGEN = ROOT / "results/replication/finngen_replication.tsv"
PARAMS = ROOT / "config/analysis_params.yml"
PHASE4 = ROOT / "config/decision_overrides_phase4.yml"

OUT_TSV = ROOT / "results/prioritization/final_tier_table_DRAFT.tsv"
OUT_MD = ROOT / "results/prioritization/final_tier_table_DRAFT.md"


def main() -> int:
    fdr = pl.read_csv(GENE_FDR, separator="\t")
    abf = pl.read_csv(ABF, separator="\t").rename({"PP.H4": "abf_pph4", "H4_H3": "abf_h4h3", "decision": "abf_decision"})
    pqtl_pqtl = pl.read_csv(PQTL_PQTL, separator="\t")
    finngen = pl.read_csv(FINNGEN, separator="\t")
    params = yaml.safe_load(PARAMS.read_text())
    phase4 = yaml.safe_load(PHASE4.read_text())

    anchors = phase4["tier_definitions"]["Tier_1A"]["members"]
    multi_causal_targets = list(phase4["multi_causal_anchor_policy"].keys())
    multi_causal_targets = [g for g in multi_causal_targets if g != "general_rule" and g != "reason"]

    # Pivot FinnGen: I9_CHD pass + I9_MI_STRICT pass
    fg_chd = finngen.filter((pl.col("endpoint") == "I9_CHD") & (pl.col("status") == "OK")).select(
        ["gene", "tier1B_pass", "p_finngen"]
    ).rename({"tier1B_pass": "fg_chd_pass", "p_finngen": "fg_chd_p"})
    fg_mi = finngen.filter((pl.col("endpoint") == "I9_MI_STRICT") & (pl.col("status") == "OK")).select(
        ["gene", "tier1B_pass"]
    ).rename({"tier1B_pass": "fg_mi_pass"})

    df = fdr.join(abf.select(["gene", "abf_pph4", "abf_h4h3", "abf_decision", "PPH4_p12_1e-06"]),
                  on="gene", how="left")
    df = df.join(fg_chd, on="gene", how="left")
    df = df.join(fg_mi, on="gene", how="left")

    # Cluster information
    cluster_map = {}
    for r in pqtl_pqtl.iter_rows(named=True):
        for g in [r.get("g1", ""), r.get("g2", "")]:
            if g:
                cluster_map[g] = {
                    "cluster": r["cluster"], "decision": r.get("decision", "?"),
                    "partner": r["g2"] if g == r["g1"] else r["g1"],
                }
    df = df.with_columns(
        pl.col("gene").map_elements(lambda g: cluster_map.get(g, {}).get("cluster", ""), return_dtype=pl.Utf8).alias("cluster"),
        pl.col("gene").map_elements(lambda g: cluster_map.get(g, {}).get("decision", ""), return_dtype=pl.Utf8).alias("cluster_decision"),
        pl.col("gene").map_elements(lambda g: cluster_map.get(g, {}).get("partner", ""), return_dtype=pl.Utf8).alias("cluster_partner"),
    )

    # Tier assignment
    def assign_tier(row: dict) -> str:
        gene = row["gene"]
        if gene in anchors:
            return "Tier_1A_anchor"
        # Multi-causal canonical (LPA, APOE, ANGPTL4 — coloc.abf no but anchor recovery)
        if gene in multi_causal_targets and gene != "general_rule":
            return "Tier_1A_anchor_or_canonical"
        # Tier 1B: abf strong/very_strong + FinnGen CHD pass + cluster not shared
        abf_pass = row.get("abf_decision", "") in ("strong", "very_strong")
        fg_pass = row.get("fg_chd_pass") == True
        cluster_shared = row.get("cluster_decision", "") == "shared_causal_likely"
        F_stat = row.get("F_stat", 0) or 0
        # Additional requirement for F<100 borderline: PP.H4 p12=1e-6 stable >= 0.80
        f_borderline = F_stat < 100 and F_stat >= 30
        f_too_low = F_stat < 30
        pph4_1e6 = row.get("PPH4_p12_1e-06", 0) or 0
        if abf_pass and fg_pass and not cluster_shared:
            if f_borderline:
                # Additional requirement for F<100: coloc PP.H4 1e-6 stable + FinnGen MI/IHD additional support
                if pph4_1e6 >= 0.80 and (row.get("fg_mi_pass") == True):
                    return "Tier_1B_with_borderline_F"
                else:
                    return "Tier_2_F_borderline"
            elif f_too_low:
                return "Tier_2_F_too_low"
            else:
                return "Tier_1B"
        if abf_pass and not fg_pass:
            return "Tier_2_no_finngen_replication"
        if abf_pass and cluster_shared:
            return "Tier_2_unresolved_cluster"
        if not abf_pass and fg_pass:
            return "Tier_2_no_coloc"
        if row.get("q_bh_gene", 1.0) < 0.05:
            return "Tier_3_MR_only"
        return "Tier_3_suggestive"

    tier_col = []
    for r in df.iter_rows(named=True):
        tier_col.append(assign_tier(r))
    df = df.with_columns(pl.Series("tier", tier_col))

    # Multi-causal canonical additions — manual if not in the fdr list
    extra_rows = []
    for g in multi_causal_targets:
        if g == "general_rule" or g == "reason":
            continue
        if g not in df["gene"].to_list():
            r = fdr.filter(pl.col("gene") == g)
            if len(r) > 0:
                continue
            # Skip if not in FDR
    df_with_tier = df.filter(pl.col("status") == "OK")

    df_with_tier.write_csv(OUT_TSV, separator="\t")

    # MD raporu
    md = ["# Phase 4F — Final Tier Table (DRAFT — before coloc.susie + deCODE)\n"]
    md.append("## Tier counts\n")
    counts = df_with_tier.group_by("tier").len().sort("len", descending=True)
    md.append("| Tier | n |\n|------|---|")
    for r in counts.iter_rows(named=True):
        md.append(f"| {r['tier']} | {r['len']} |")
    md.append("")
    md.append("---\n")

    for tier_label in ["Tier_1A_anchor", "Tier_1A_anchor_or_canonical",
                        "Tier_1B", "Tier_1B_with_borderline_F",
                        "Tier_2_F_borderline", "Tier_2_F_too_low",
                        "Tier_2_no_finngen_replication", "Tier_2_no_coloc",
                        "Tier_2_unresolved_cluster",
                        "Tier_3_MR_only"]:
        sub = df_with_tier.filter(pl.col("tier") == tier_label).sort("q_bh_gene")
        if len(sub) == 0:
            continue
        md.append(f"## {tier_label} (n={len(sub)})\n")
        md.append("| Gene | OR (95% CI) | q | F | abf PP.H4 | abf p12=1e-6 | FinnGen CHD p | Cluster |")
        md.append("|------|-------------|---|---|----------:|-------------:|--------------:|---------|")
        for r in sub.iter_rows(named=True):
            cluster_info = ""
            if r.get("cluster"):
                cluster_info = f"{r['cluster']} ({r.get('cluster_decision','')})"
            fg_p = r.get("fg_chd_p", "—")
            try:
                fg_p_str = f"{float(fg_p):.2e}" if fg_p else "—"
            except (ValueError, TypeError):
                fg_p_str = str(fg_p)
            try:
                pph4_str = f"{float(r['abf_pph4']):.3f}" if r.get('abf_pph4') is not None else "—"
            except (ValueError, TypeError):
                pph4_str = "—"
            try:
                pph4_1e6_val = r.get("PPH4_p12_1e-06")
                pph4_1e6_str = f"{float(pph4_1e6_val):.3f}" if pph4_1e6_val is not None else "—"
            except (ValueError, TypeError):
                pph4_1e6_str = "—"
            md.append(
                f"| **{r['gene']}** | "
                f"{r['OR']:.3f} ({r['OR_lci']:.3f}–{r['OR_uci']:.3f}) | "
                f"{r['q_bh_gene']:.2e} | {r['F_stat']:.0f} | "
                f"{pph4_str} | "
                f"{pph4_1e6_str} | "
                f"{fg_p_str} | {cluster_info} |"
            )
        md.append("")

    md.append("## Notes (state without coloc.susie + deCODE added)\n")
    md.append("- **coloc.susie** (Phase 4B) is running; once results are available, Tier 1B promotion can be made for LPA/APOE/ANGPTL4 + ambiguous cluster (FES/FURIN).")
    md.append("- **deCODE pQTL** (Phase 4E) has not run yet; cross-platform replication will be evaluated for final Tier 1B approval.")
    md.append("- F<100 borderline: Tier 1B when PP.H4 p12=1e-6 ≥0.80 + FinnGen MI/IHD additional support (e.g., PECAM1 F=40).")
    md.append("- C1S/C1R unresolved cluster (shared_causal_likely): not counted as a single target; a locus claim is made.")
    md.append("- VAMP5/VAMP8 + CELSR2/SORT1 distinct causal: evaluated as an independent target (gene-level Tier decision).")

    OUT_MD.write_text("\n".join(md))
    print(f"Written: {OUT_TSV}\n        {OUT_MD}")
    print()
    print("=== Tier counts ===")
    print(counts)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
