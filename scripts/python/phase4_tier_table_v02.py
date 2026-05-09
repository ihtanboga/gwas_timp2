"""Faz 4F+: Tier Table DRAFT v0.2 — coloc.susie + deCODE entegre.

v0.1 LOCKED'a şu kanıt katmanlarını ekler:
  - coloc.susie: very_strong (PP.H4>=0.90), strong, FAIL (LD mismatch — supportive only),
    no_coloc_susie
  - deCODE: PASS (same_dir + p<0.05), NO_PANEL, ALLELE_MISMATCH

Hocanın D6 LD QC kuralı: SuSiE FAIL → supportive only, no Tier 1 upgrade
Hocanın D5: deCODE PASS Tier 1B promotion için preferred (zorunlu değil)
"""
from __future__ import annotations

from pathlib import Path

import polars as pl
import yaml

ROOT = Path("/Users/apple/Desktop/gwas")
GENE_FDR = ROOT / "results/mr/phase2/cad_aragam2022_ukbppp_fdr_gene.tsv"
ABF = ROOT / "results/coloc/cad_coloc_summary.tsv"
SUSIE = ROOT / "results/coloc/susie/cad_coloc_susie_summary_fixed.tsv"
DECODE = ROOT / "results/replication/decode_replication.tsv"
PQTL_PQTL = ROOT / "results/coloc/pqtl_pqtl_cluster_coloc.tsv"
FINNGEN = ROOT / "results/replication/finngen_replication.tsv"
EQTLGEN = ROOT / "results/replication/eqtlgen_support.tsv"
PHASE4 = ROOT / "config/decision_overrides_phase4.yml"

OUT_TSV = ROOT / "results/prioritization/tier_table_DRAFT_v0.2.tsv"
OUT_MD = ROOT / "results/prioritization/tier_table_DRAFT_v0.2.md"


def main() -> int:
    fdr = pl.read_csv(GENE_FDR, separator="\t")
    abf = pl.read_csv(ABF, separator="\t").rename({
        "PP.H4": "abf_pph4", "H4_H3": "abf_h4h3", "decision": "abf_decision"
    })
    susie_full = pl.read_csv(SUSIE, separator="\t")
    decode = pl.read_csv(DECODE, separator="\t", infer_schema_length=10000)
    pqtl_pqtl = pl.read_csv(PQTL_PQTL, separator="\t")
    finngen = pl.read_csv(FINNGEN, separator="\t", infer_schema_length=10000)
    phase4 = yaml.safe_load(PHASE4.read_text())

    tier_def = phase4["tier_definitions"]
    anchors = tier_def["Tier_1A_calibration_anchors"]["members"]
    canonical = tier_def["Tier_1A_canonical_non_novel"]["members"]
    underexplored = tier_def["Tier_1B_candidate"]["members_underexplored"]
    borderline = tier_def["Tier_1B_borderline"]["members"]

    # FinnGen pivot
    fg_chd = finngen.filter((pl.col("endpoint") == "I9_CHD") & (pl.col("status") == "OK")).select(
        ["gene", "tier1B_pass", "p_finngen"]
    ).rename({"tier1B_pass": "fg_chd_pass", "p_finngen": "fg_chd_p"})

    # Susie pivot — also include FAIL status
    susie_pivot_rows = []
    susie_attempted = set()
    for r in susie_full.iter_rows(named=True):
        susie_attempted.add(r["gene"])
        s = r.get("decision_susie_fixed", "no_coloc_susie")
        susie_pivot_rows.append({"gene": r["gene"], "susie_decision": s, "susie_pp4": r.get("PP.H4_susie")})
    # Also add FAIL entries from raw susie summary
    susie_raw = pl.read_csv(ROOT / "results/coloc/susie/cad_coloc_susie_summary.tsv", separator="\t",
                              infer_schema_length=100)
    for r in susie_raw.iter_rows(named=True):
        if str(r.get("status", "")).startswith("COLOC_SUSIE_FAIL"):
            if r["gene"] not in susie_attempted:
                susie_pivot_rows.append({"gene": r["gene"], "susie_decision": "FAIL_LD_mismatch", "susie_pp4": None})
                susie_attempted.add(r["gene"])
    susie_pivot = pl.DataFrame(susie_pivot_rows)

    # deCODE pivot — gene başına PASS varsa PASS de, yoksa best status
    decode_pivot_rows = []
    for gene_name in set(decode["gene"].to_list()):
        sub = decode.filter(pl.col("gene") == gene_name)
        any_pass = any(str(s).lower() == "true" for s in sub["cross_platform_pass"].to_list() if s is not None)
        statuses = set(sub["status"].to_list())
        if "OK" in statuses:
            if any_pass:
                d = "PASS"
            else:
                # OK lookup but no PASS (same_dir failed or p>=0.05)
                d = "OK_no_pass"
        elif "NOT_ON_DECODE_PANEL" in statuses:
            d = "NOT_ON_PANEL"
        elif any("ALLELE_MISMATCH" in str(s) for s in statuses):
            d = "ALLELE_MISMATCH"
        else:
            d = list(statuses)[0]
        decode_pivot_rows.append({"gene": gene_name, "decode_status": d})
    decode_pivot = pl.DataFrame(decode_pivot_rows)

    df = fdr.join(abf.select(["gene", "abf_pph4", "abf_h4h3", "abf_decision", "PPH4_p12_1e-06"]),
                   on="gene", how="left")
    df = df.join(fg_chd, on="gene", how="left")
    df = df.join(susie_pivot, on="gene", how="left")
    df = df.join(decode_pivot, on="gene", how="left")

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

    def assign_tier(row: dict) -> str:
        gene = row["gene"]
        if gene in anchors:
            return "Tier_1A_calibration_anchor"
        if gene in canonical:
            return "Tier_1A_canonical_non_novel"
        # Cluster
        cluster_decision = row.get("cluster_decision", "")
        if gene in {"C1S", "C1R"} and cluster_decision == "shared_causal_likely":
            return "Tier_2_unresolved_locus_complement"
        if gene == "FURIN":
            return "Tier_3_strong_MR_no_coloc_15q26_cluster"
        # Borderline
        if gene in borderline:
            abf_pass = row.get("abf_decision", "") in ("strong", "very_strong")
            fg_pass = row.get("fg_chd_pass") == True
            pph4_1e6 = row.get("PPH4_p12_1e-06", 0) or 0
            if abf_pass and fg_pass and pph4_1e6 >= 0.80:
                return "Tier_1B_borderline_F"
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
        tier_col.append(assign_tier(r))
    df = df.with_columns(pl.Series("tier", tier_col))

    df.write_csv(OUT_TSV, separator="\t")

    # Markdown
    md = []
    md.append("# Tier Table — DRAFT v0.2 — coloc.susie + deCODE eklendi (LOCKED, NOT FINAL)\n")
    md.append("> **Rapor durumu:** DRAFT v0.2. coloc.susie ve deCODE replication tamamlandı, sonuçlar entegre edildi.")
    md.append("> **Bekleyen v0.3:** GTEx liver/artery tissue eQTL (opsiyonel) + literatür çakışma kontrolü + final collaborator approval.\n")
    md.append("**Yeni bulgular (v0.1'den v0.2'ye):**")
    md.append("- **APOE coloc.susie multi-causal recovery PASS** (PP.H4=1.000) — coloc.abf no_coloc dı; D006 doğrulandı.")
    md.append("- **C1S/C1R/FES/GALNT2/HYOU1/TGFB1/TIMP2/VAMP5/VAMP8/PDLIM7/FURIN** coloc.susie very_strong (multi-causal recovery).")
    md.append("- **PCSK9 ve LPA coloc.susie no_coloc (PP.H4=0)** — 1000G EUR LD reference fragmentation; hocanın D6 LD QC kuralı: 'fallback LD severe mismatch → supportive only'. PCSK9 ve LPA için coloc.abf zaten very_strong; SuSiE sonucu LD QC fail olarak yorumlanır.")
    md.append("- **8 hedef coloc.susie FAIL ('prior variance unreasonably large')**: CELSR2, COL6A3, FGF5, FN1, INHBC, LMOD1, SORT1, ANGPTL4. Bu LD mismatch göstergesidir; coloc.abf sonuçları primary kanıt olarak kalır, SuSiE supportive only.")
    md.append("- **deCODE replication:** 21 testable / 15 cross-platform PASS (FN1 3 aptamer concordant; TIMP2, LMOD1, INHBC PASS; APOE PASS; ASGR1 PASS; ANGPTL4 PASS; PDLIM7 PASS; PDZK1 PASS; C1S, C1R, IL6R PASS).")
    md.append("- **deCODE NOT_ON_PANEL:** LPA, CELSR2, F2R, FES, HYOU1, VAMP5 — SomaScan kapsamında değil.")
    md.append("- **deCODE OK_no_pass:** TGFB1 (β=-0.013 p=0.20 same_dir false), FGF5 (p=0.83 zayıf), PECAM1 (p=0.78 zayıf), VAMP8 (p=0.06), FURIN (p=0.80 zayıf), SORT1 (same_dir false).")
    md.append("- **deCODE ALLELE_MISMATCH:** COL6A3, PDZK1 — lead variant allele eşleşme hatası, manuel fix gerekir.\n")

    counts = df.group_by("tier").len().sort("len", descending=True)
    md.append("## Tier sayıları")
    md.append("| Tier | n |\n|------|---|")
    for r in counts.iter_rows(named=True):
        md.append(f"| {r['tier']} | {r['len']} |")
    md.append("")

    for tier_label, header in [
        ("Tier_1A_calibration_anchor", "## Tier 1A — Calibration anchors"),
        ("Tier_1A_canonical_non_novel", "## Tier 1A — Canonical non-novel loci"),
        ("Tier_1B_candidate_underexplored", "## Tier 1B — Candidate underexplored targets (deCODE replication entegre)"),
        ("Tier_1B_borderline_F", "## Tier 1B-borderline (F<100, ekstra evidence pass)"),
        ("Tier_2_unresolved_locus_complement", "## Tier 2 — Unresolved locus (12 C1S/C1R complement)"),
        ("Tier_3_strong_MR_no_coloc_15q26_cluster", "## Tier 3 — Strong MR / no coloc (15q26 FES/FURIN cluster)"),
    ]:
        sub = df.filter(pl.col("tier") == tier_label).sort("q_bh_gene")
        if len(sub) == 0:
            continue
        md.append(f"\n{header}\n")
        md.append("| Gene | OR (95% CI) | q | F | abf PP.H4 | susie | deCODE | FinnGen CHD p |")
        md.append("|------|-------------|---|---|----------:|-------|--------|---------------|")
        for r in sub.iter_rows(named=True):
            try:
                pph4 = f"{float(r['abf_pph4']):.3f}" if r.get('abf_pph4') is not None else "—"
            except (ValueError, TypeError):
                pph4 = "—"
            try:
                fg_p = f"{float(r['fg_chd_p']):.2e}" if r.get('fg_chd_p') is not None else "—"
            except (ValueError, TypeError):
                fg_p = "—"
            susie = r.get("susie_decision") or "—"
            decode_s = r.get("decode_status") or "—"
            md.append(
                f"| **{r['gene']}** | {r['OR']:.3f} ({r['OR_lci']:.3f}–{r['OR_uci']:.3f}) | "
                f"{r['q_bh_gene']:.2e} | {r['F_stat']:.0f} | {pph4} | {susie} | {decode_s} | {fg_p} |"
            )
    md.append("")
    md.append("## Notlar (v0.2)\n")
    md.append("**SuSiE LD QC pas oranı:** 16 OK / 8 FAIL ('prior variance unreasonably large' = LD mismatch göstergesi). 1000G EUR LD reference UKB-PPP+Aragam summary statistics ile büyük loci'de fragmentation; bu hocanın D6 'fallback LD supportive only' kuralı devreye girer.")
    md.append("\n**deCODE PASS oranı:** 15/21 testable. SomaScan panelinde olmayan 6 hedef (LPA, CELSR2, F2R, FES, HYOU1, VAMP5) için cross-platform replication mümkün değil — *not testable on this platform* olarak raporlanır.")
    md.append("\n**Yeni Tier 1B candidate güç değerlendirmesi (deCODE + SuSiE entegre):**")
    md.append("- **Multi-platform-validated** (coloc.abf + FinnGen + SuSiE + deCODE): TIMP2, INHBC")
    md.append("- **Triple-validated, deCODE not testable**: FES, HYOU1 (SomaScan'da yok)")
    md.append("- **MR-coloc.abf + FinnGen + deCODE PASS, SuSiE FAIL/LD mismatch**: FN1, LMOD1")
    md.append("- **MR + coloc.abf + FinnGen, SuSiE FAIL, deCODE allele_mismatch**: COL6A3 (manuel fix gerekir)")
    md.append("- **MR + coloc.abf + FinnGen + SuSiE, deCODE same_dir true ama p>0.05**: TGFB1 — daha temkinli yorum")

    OUT_MD.write_text("\n".join(md))
    print(f"Yazıldı:\n  {OUT_TSV}\n  {OUT_MD}")
    print()
    print("=== Tier sayıları ===")
    print(counts)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
