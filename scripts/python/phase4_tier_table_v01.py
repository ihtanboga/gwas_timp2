"""Faz 4F — Final Tier Table DRAFT v0.1 (hocanın 2026-05-09 düzeltmeleri).

KRİTİK DİL KURALLARI:
- "validated novel target" YASAK → "Tier 1B candidate target"
- "final" YASAK → "DRAFT v0.1"
- "novel discovery" sadece underexplored kategori için kullanılabilir, anchor/canonical için DEĞİL
- "deCODE pending" hatırlatması zorunlu

Çıktılar:
  - results/prioritization/tier_table_DRAFT_v0.1.tsv
  - results/prioritization/tier_table_DRAFT_v0.1.md
  - results/prioritization/tier_accounting.tsv  ← denominator reconciliation
"""
from __future__ import annotations

from pathlib import Path

import polars as pl
import yaml

ROOT = Path("/Users/apple/Desktop/gwas")
GENE_FDR = ROOT / "results/mr/phase2/cad_aragam2022_ukbppp_fdr_gene.tsv"
ANALYTE_FDR = ROOT / "results/mr/phase2/cad_aragam2022_ukbppp_fdr_analyte.tsv"
RAW = ROOT / "results/mr/phase2/cad_aragam2022_ukbppp_proteome_raw.tsv"
ABF = ROOT / "results/coloc/cad_coloc_summary.tsv"
PQTL_PQTL = ROOT / "results/coloc/pqtl_pqtl_cluster_coloc.tsv"
FINNGEN = ROOT / "results/replication/finngen_replication.tsv"
PHASE4 = ROOT / "config/decision_overrides_phase4.yml"

OUT_TSV = ROOT / "results/prioritization/tier_table_DRAFT_v0.1.tsv"
OUT_MD = ROOT / "results/prioritization/tier_table_DRAFT_v0.1.md"
OUT_ACCOUNTING = ROOT / "results/prioritization/tier_accounting.tsv"


def main() -> int:
    fdr = pl.read_csv(GENE_FDR, separator="\t")
    analyte = pl.read_csv(ANALYTE_FDR, separator="\t")
    raw = pl.read_csv(RAW, separator="\t")
    abf = pl.read_csv(ABF, separator="\t").rename({"PP.H4": "abf_pph4", "H4_H3": "abf_h4h3", "decision": "abf_decision"})
    pqtl_pqtl = pl.read_csv(PQTL_PQTL, separator="\t")
    finngen = pl.read_csv(FINNGEN, separator="\t")
    phase4 = yaml.safe_load(PHASE4.read_text())

    tier_def = phase4["tier_definitions"]
    anchors = tier_def["Tier_1A_calibration_anchors"]["members"]
    canonical = tier_def["Tier_1A_canonical_non_novel"]["members"]
    underexplored = tier_def["Tier_1B_candidate"]["members_underexplored"]
    borderline = tier_def["Tier_1B_borderline"]["members"]
    unresolved_clusters = ["12_C1S_C1R", "15q26_FES_FURIN"]
    unresolved_member_genes = {"C1S", "C1R", "FES", "FURIN"}

    # FinnGen pivot
    fg_chd = finngen.filter((pl.col("endpoint") == "I9_CHD") & (pl.col("status") == "OK")).select(
        ["gene", "tier1B_pass", "p_finngen"]
    ).rename({"tier1B_pass": "fg_chd_pass", "p_finngen": "fg_chd_p"})

    df = fdr.join(abf.select(["gene", "abf_pph4", "abf_h4h3", "abf_decision", "PPH4_p12_1e-06"]),
                  on="gene", how="left")
    df = df.join(fg_chd, on="gene", how="left")

    # Cluster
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
    )

    def assign_tier(row: dict) -> str:
        gene = row["gene"]
        if gene in anchors:
            return "Tier_1A_calibration_anchor"
        if gene in canonical:
            return "Tier_1A_canonical_non_novel"
        # C1S/C1R shared causal → unresolved locus
        cluster_decision = row.get("cluster_decision", "")
        if gene in {"C1S", "C1R"} and cluster_decision == "shared_causal_likely":
            return "Tier_2_unresolved_locus_complement"
        # FES + FURIN ambiguous cluster (FES coloc-pass kalsa bile cluster flag taşır)
        if gene == "FURIN":
            return "Tier_3_strong_MR_no_coloc_15q26_cluster"
        if gene in borderline:
            # PECAM1 specific check
            abf_pass = row.get("abf_decision", "") in ("strong", "very_strong")
            fg_pass = row.get("fg_chd_pass") == True
            pph4_1e6 = row.get("PPH4_p12_1e-06", 0) or 0
            if abf_pass and fg_pass and pph4_1e6 >= 0.80:
                return "Tier_1B_borderline_F"
        if gene in underexplored:
            abf_pass = row.get("abf_decision", "") in ("strong", "very_strong")
            fg_pass = row.get("fg_chd_pass") == True
            if abf_pass and fg_pass:
                # FES için ek 15q26 cluster flag
                return "Tier_1B_candidate_underexplored"
            elif abf_pass and not fg_pass:
                return "Tier_2_no_finngen_replication"
            elif fg_pass and not abf_pass:
                return "Tier_2_no_coloc"
        # Genel kural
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

    # ───────────────────────────── tier_accounting.tsv ──────────────────────────
    accounting_rows = []
    accounting_rows.append({"step": "panel_total_analytes", "n": len(raw)})
    accounting_rows.append({"step": "OK_status_analytes", "n": len(raw.filter(pl.col("status") == "OK"))})
    accounting_rows.append({"step": "OK_status_uniprot_collapsed_genes", "n": len(fdr)})
    accounting_rows.append({"step": "duplicate_analytes_collapsed_count",
                            "n": len(raw.filter(pl.col("status") == "OK")) - len(fdr)})
    accounting_rows.append({"step": "gene_level_q_lt_0.05", "n": len(fdr.filter(pl.col("q_bh_gene") < 0.05))})
    accounting_rows.append({"step": "gene_level_q_ge_0.05_OK", "n": len(fdr.filter(pl.col("q_bh_gene") >= 0.05))})
    accounting_rows.append({"step": "gene_level_q_lt_0.10", "n": len(fdr.filter(pl.col("q_bh_gene") < 0.10))})
    accounting_rows.append({"step": "Tier_1A_calibration_anchors", "n": sum(1 for g in df["gene"].to_list() if g in anchors)})
    accounting_rows.append({"step": "Tier_1A_canonical_non_novel", "n": sum(1 for g in df["gene"].to_list() if g in canonical)})
    counts = df.group_by("tier").len().sort("len", descending=True)
    for r in counts.iter_rows(named=True):
        accounting_rows.append({"step": f"tier_count_{r['tier']}", "n": r["len"]})
    accounting_rows.append({"step": "tier_total_check (must equal OK_status_uniprot_collapsed_genes)", "n": int(counts["len"].sum())})

    pl.DataFrame(accounting_rows).write_csv(OUT_ACCOUNTING, separator="\t")

    # ─────────────────────────── Markdown DRAFT v0.1 ────────────────────────────
    md = []
    md.append("# Tier Table — DRAFT v0.1 — deCODE + coloc.susie pending (LOCKED, NOT FINAL)\n")
    md.append("> **Rapor durumu:** DRAFT v0.1 LOCKED. Hocanın 2026-05-09 düzeltme setine göre yazıldı; v0.1 onaylandı.")
    md.append("> Coloc.susie + deCODE pQTL replication tamamlanmadan **FINAL** sayılmaz; yeni hit eklenmez.")
    md.append("> Sıradaki amaç: 8–9 güçlü adayı SuSiE + deCODE ile sağlamlaştırmak veya dürüstçe downgrade etmek.\n")
    md.append("**Kritik dil kuralları:**")
    md.append("- 'Validated novel target' YASAK; doğru ifade: *MR-coloc-FinnGen supported Tier 1B candidate target; deCODE pending*.")
    md.append("- Calibration anchors (PCSK9, LPA, IL6R, F2R, ASGR1) novel SAYILMAZ; pipeline kalibrasyonu.")
    md.append("- Canonical non-novel loci (APOE, ANGPTL4, CELSR2, FGF5, GALNT2) novel SAYILMAZ; bilinen CAD/lipid biology.")
    md.append("- C1S/C1R locus-level claim ('shared causal complement locus, causal gene unresolved'); ayrı drug target SAYILMAZ.")
    md.append("- FES + 15q26 FES/FURIN cluster flag taşır; multi-protein review pending.\n")

    md.append("## Tier accounting (denominator reconciliation)\n")
    md.append("| Step | n |\n|------|---|")
    for r in accounting_rows:
        md.append(f"| {r['step']} | {r['n']} |")
    md.append("")

    # Tier 1A — anchors
    md.append("## Tier 1A — Calibration anchors (5)\n")
    md.append("Pipeline calibration; **NOT counted as discovery**.\n")
    sub = df.filter(pl.col("gene").is_in(anchors))
    md.append("| Gene | OR (95% CI) | q | F | abf PP.H4 | FinnGen CHD p | Drug |")
    md.append("|------|-------------|---|---|----------:|--------------:|------|")
    drug_map = {"PCSK9": "alirocumab/evolocumab/inclisiran", "LPA": "pelacarsen",
                 "IL6R": "tocilizumab (shedding proxy)", "F2R": "vorapaxar",
                 "ASGR1": "clinical candidates emerging"}
    for r in sub.iter_rows(named=True):
        fg = r.get("fg_chd_p", "—")
        try:
            fg_str = f"{float(fg):.2e}" if fg is not None else "—"
        except (ValueError, TypeError):
            fg_str = "—"
        try:
            pph4 = f"{float(r['abf_pph4']):.3f}" if r.get('abf_pph4') is not None else "—"
        except (ValueError, TypeError):
            pph4 = "—"
        md.append(f"| **{r['gene']}** | {r['OR']:.3f} ({r['OR_lci']:.3f}–{r['OR_uci']:.3f}) | "
                   f"{r['q_bh_gene']:.2e} | {r['F_stat']:.0f} | {pph4} | {fg_str} | "
                   f"{drug_map.get(r['gene'], '—')} |")
    md.append("")

    # Tier 1A — canonical
    md.append("## Tier 1A — Canonical non-novel loci (5)\n")
    md.append("Bilinen CAD/lipid/BP biology; target-level support; **NOT counted as novel discovery**.\n")
    md.append("Coloc.abf no_coloc / PP.H3 dominant → single-causal coloc.abf limitasyonu olarak yorumlanır; coloc.susie sonrası reassess.\n")
    sub = df.filter(pl.col("gene").is_in(canonical))
    md.append("| Gene | OR (95% CI) | q | F | abf decision | abf PP.H4 | FinnGen CHD p | Notlar |")
    md.append("|------|-------------|---|---|--------------|----------:|--------------:|--------|")
    notes_canonical = {
        "APOE": "kanonik lipid/CAD/Alzheimer; multi-causal locus",
        "ANGPTL4": "LoF protective (clinical anchor support); coloc.abf no_coloc",
        "CELSR2": "1p13 SORT1/CELSR2/PSRC1 kanonik CAD lokus; distinct causal vs SORT1",
        "FGF5": "BP locus, CAD ile bilinen ilişki",
        "GALNT2": "lipid GWAS hit",
    }
    for r in sub.iter_rows(named=True):
        fg = r.get("fg_chd_p", "—")
        try:
            fg_str = f"{float(fg):.2e}" if fg is not None else "—"
        except (ValueError, TypeError):
            fg_str = "—"
        try:
            pph4 = f"{float(r['abf_pph4']):.3f}" if r.get('abf_pph4') is not None else "—"
        except (ValueError, TypeError):
            pph4 = "—"
        md.append(f"| **{r['gene']}** | {r['OR']:.3f} ({r['OR_lci']:.3f}–{r['OR_uci']:.3f}) | "
                   f"{r['q_bh_gene']:.2e} | {r['F_stat']:.0f} | "
                   f"{r.get('abf_decision','—')} | {pph4} | {fg_str} | "
                   f"{notes_canonical.get(r['gene'], '—')} |")
    md.append("")

    # Tier 1B candidate (underexplored)
    md.append("## Tier 1B — MR-coloc-FinnGen supported candidate targets (deCODE pending)\n")
    md.append("Underexplored kardiyovasküler hedef adayları. **'Validated novel' DEĞİL, 'candidate'.**\n")
    md.append("Final onay için deCODE cross-platform replication ve coloc.susie sonuçları bekleniyor.\n")
    sub = df.filter(pl.col("tier") == "Tier_1B_candidate_underexplored").sort("q_bh_gene")
    md.append("| Gene | OR (95% CI) | q | F | abf PP.H4 | abf p12=1e-6 stable | FinnGen CHD p | Cluster flag |")
    md.append("|------|-------------|---|---|----------:|--------------------:|--------------:|--------------|")
    for r in sub.iter_rows(named=True):
        fg = r.get("fg_chd_p", "—")
        try:
            fg_str = f"{float(fg):.2e}" if fg is not None else "—"
        except (ValueError, TypeError):
            fg_str = "—"
        try:
            pph4 = f"{float(r['abf_pph4']):.3f}"
        except (ValueError, TypeError):
            pph4 = "—"
        try:
            pph4_1e6_val = r.get("PPH4_p12_1e-06")
            pph4_1e6 = f"{float(pph4_1e6_val):.3f}" if pph4_1e6_val is not None else "—"
        except (ValueError, TypeError):
            pph4_1e6 = "—"
        cluster_flag = "**15q26 FES/FURIN cluster**" if r['gene'] == 'FES' else r.get('cluster','')
        md.append(f"| **{r['gene']}** | {r['OR']:.3f} ({r['OR_lci']:.3f}–{r['OR_uci']:.3f}) | "
                   f"{r['q_bh_gene']:.2e} | {r['F_stat']:.0f} | {pph4} | {pph4_1e6} | {fg_str} | "
                   f"{cluster_flag} |")
    md.append("")

    # Borderline F
    md.append("## Tier 1B-borderline (F<100, ekstra evidence pass)\n")
    md.append("> **PECAM1 not:** F=40 olmasına rağmen PP.H4 stable + FinnGen p çok güçlü olduğu için Tier 1B-borderline kabul edildi.")
    md.append("> Hocanın v0.1 kararı: deCODE/eQTL gelmeden **ana 'discovery highlight' olarak tek başına öne çıkarma**.\n")
    sub = df.filter(pl.col("tier") == "Tier_1B_borderline_F")
    if len(sub) > 0:
        md.append("F=30–100 için hocanın D17 instrument_strength_tier_policy kuralı: PP.H4 p12=1e-6 ≥0.80 + FinnGen replication.\n")
        md.append("| Gene | F | OR | abf PP.H4 | abf p12=1e-6 | FinnGen CHD p | Notlar |")
        md.append("|------|---|------|----------:|-------------:|--------------:|--------|")
        for r in sub.iter_rows(named=True):
            try:
                pph4_1e6_val = r.get("PPH4_p12_1e-06")
                pph4_1e6 = f"{float(pph4_1e6_val):.3f}" if pph4_1e6_val is not None else "—"
            except (ValueError, TypeError):
                pph4_1e6 = "—"
            try:
                fg_str = f"{float(r['fg_chd_p']):.2e}"
            except (ValueError, TypeError):
                fg_str = "—"
            md.append(f"| **{r['gene']}** | {r['F_stat']:.0f} | {r['OR']:.3f} | "
                       f"{r['abf_pph4']:.3f} | {pph4_1e6} | {fg_str} | F borderline notu |")
    md.append("")

    # Unresolved locus
    md.append("## Tier 2 — Unresolved locus-level signals (gene-level claim YASAK)\n")
    sub = df.filter(pl.col("tier") == "Tier_2_unresolved_locus_complement")
    md.append("### 12 — C1S + C1R complement locus (shared_causal_likely)\n")
    md.append("Bu lokus için target claim **gene-level değil locus-level**. Methods'ta:")
    md.append("> *Shared causal complement locus at chromosome 12; causal gene unresolved (C1S vs C1R; pQTL-pQTL coloc PP.H4=0.995). Reported as a locus-level signal pending SuSiE/conditional analysis.*\n")
    if len(sub) > 0:
        md.append("| Gene | OR | q | abf PP.H4 | FinnGen CHD p |")
        md.append("|------|------|---|----------:|--------------:|")
        for r in sub.iter_rows(named=True):
            try:
                fg_str = f"{float(r['fg_chd_p']):.2e}"
            except (ValueError, TypeError):
                fg_str = "—"
            md.append(f"| {r['gene']} | {r['OR']:.3f} | {r['q_bh_gene']:.2e} | {r['abf_pph4']:.3f} | {fg_str} |")
    md.append("")

    md.append("### 15q26 — FES + FURIN cluster (FES coloc-pass; FURIN strong_MR_no_coloc)\n")
    md.append("**FES Tier 1B candidate** olarak listelenir AMA cluster flag taşır.")
    md.append("**FURIN Tier 3** (strong_MR_no_coloc); SuSiE/conditional gerekli.\n")

    # Tier 3 özetleri
    md.append("## Tier 3 özet sayıları\n")
    md.append("| Tier 3 alt-kategori | n |\n|---------------------|---|")
    for r in counts.filter(pl.col("tier").str.starts_with("Tier_3")).iter_rows(named=True):
        md.append(f"| {r['tier']} | {r['len']} |")
    md.append("")

    md.append("## Story framing (hocanın v0.1 dil rehberi)\n")
    md.append("> *'Sert filtrelerden geçen kardiyovasküler protein hedefleri için güvenilir adjudication framework + birkaç güçlü underexplored aday.'*\n")
    md.append("DEĞİL: *'çok sayıda yeni hedef bulduk'*.\n")
    md.append("## Mail durumu\n")
    md.append("**Şu an mail GÖNDERİLMEZ.** coloc.susie + deCODE + denominator reconciliation bittikten sonra konsolide mail.")

    OUT_MD.write_text("\n".join(md))
    print(f"Yazıldı:\n  {OUT_TSV}\n  {OUT_MD}\n  {OUT_ACCOUNTING}")
    print()
    print("=== Tier sayıları (DRAFT v0.1) ===")
    print(counts)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
