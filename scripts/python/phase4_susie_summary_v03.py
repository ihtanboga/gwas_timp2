"""v0.3 — coloc.susie summary fixed with proper LD-QC accounting.

Hocanın 3.1 talebi: gerçek decision label kontrol + per-locus interpretation.
Kolonlar: gene, n_matched, cs_pqtl, cs_cad, cs_pairs, max_pair_PP.H4,
          decision_fixed, ld_qc_status, interpretation
"""
from __future__ import annotations

from pathlib import Path

import polars as pl

ROOT = Path("/Users/apple/Desktop/gwas")
RAW = ROOT / "results/coloc/susie/cad_coloc_susie_summary.tsv"
ABF = ROOT / "results/coloc/cad_coloc_summary.tsv"
OUT = ROOT / "results/coloc/susie/cad_coloc_susie_summary_fixed_v0.3.tsv"
OUT_MD = ROOT / "results/coloc/susie/cad_coloc_susie_summary_fixed_v0.3.md"


def main() -> int:
    raw = pl.read_csv(RAW, separator="\t", infer_schema_length=100)
    abf = pl.read_csv(ABF, separator="\t").select(["gene", "PP.H4", "decision"]).rename({
        "PP.H4": "abf_pph4", "decision": "abf_decision"
    })

    rows = []
    for r in raw.iter_rows(named=True):
        gene = r["gene"]
        status = str(r.get("status", ""))

        out: dict = {"gene": gene}

        # SuSiE convergence FAIL ile başlayanları LD QC fail diye işaretle
        if status.startswith("COLOC_SUSIE_FAIL"):
            out.update({
                "n_matched": None,
                "cs_pqtl": None,
                "cs_cad": None,
                "cs_pairs": None,
                "max_pair_PP.H4": None,
                "decision_fixed": "FAIL_LD_mismatch",
                "ld_qc_status": "FAIL_susie_prior_variance_unreasonable",
                "interpretation": "SuSiE failed to converge — characteristic LD-mismatch signature; "
                                   "supportive only, not used to upgrade tier",
            })
            rows.append(out)
            continue

        n_matched = r.get("n_matched") or 0
        cs_pq = int(r.get("n_cs_pqtl") or 0)
        cs_cad = int(r.get("n_cs_cad") or 0)
        cs_pairs = int(r.get("n_cs_pairs") or 0)
        max_pp4 = float(r.get("PP.H4_susie") or 0.0)

        # decision_fixed
        if max_pp4 >= 0.90:
            decision = "very_strong_susie"
        elif max_pp4 >= 0.80:
            decision = "strong_susie"
        else:
            decision = "no_coloc_susie"

        # LD QC interpretation
        # If SuSiE found many credible sets at both pQTL and CAD but max_pp4 ~0,
        # this is "fragmentation under inadequate LD" rather than absent colocalization.
        if cs_pairs >= 30 and max_pp4 < 0.05:
            ld_qc = "WARN_fragmentation_pattern"
            interp = ("Many credible-set pairs (>=30) with PP.H4 ~0 — characteristic "
                       "credible-set fragmentation pattern under inadequate LD reference; "
                       "treat as inconclusive, not as evidence against colocalization")
        elif decision in ("very_strong_susie", "strong_susie"):
            ld_qc = "OK"
            interp = (f"Multi-causal recovery: PP.H4 = {max_pp4:.3f} from {cs_pairs} "
                       f"credible-set pairs (cs_pqtl={cs_pq}, cs_cad={cs_cad})")
        else:
            ld_qc = "OK"
            interp = "SuSiE returned no colocalized credible-set pair"

        out.update({
            "n_matched": int(n_matched),
            "cs_pqtl": cs_pq,
            "cs_cad": cs_cad,
            "cs_pairs": cs_pairs,
            "max_pair_PP.H4": round(max_pp4, 6),
            "decision_fixed": decision,
            "ld_qc_status": ld_qc,
            "interpretation": interp,
        })
        rows.append(out)

    df = pl.DataFrame(rows)
    df = df.join(abf, on="gene", how="left")
    df.write_csv(OUT, separator="\t")

    # Counts
    n_total = len(df)
    n_vstrong = len(df.filter(pl.col("decision_fixed") == "very_strong_susie"))
    n_strong = len(df.filter(pl.col("decision_fixed") == "strong_susie"))
    n_no = len(df.filter(pl.col("decision_fixed") == "no_coloc_susie"))
    n_fail = len(df.filter(pl.col("decision_fixed") == "FAIL_LD_mismatch"))
    n_warn = len(df.filter(pl.col("ld_qc_status") == "WARN_fragmentation_pattern"))

    md = [
        "# coloc.susie summary — fixed v0.3 (decision-label bug repaired + LD QC interpretation)",
        "",
        f"**Total loci attempted:** {n_total}",
        f"**very_strong_susie (PP.H4 >= 0.90):** {n_vstrong}",
        f"**strong_susie (PP.H4 0.80–0.90):** {n_strong}",
        f"**no_coloc_susie (PP.H4 < 0.80, including LD-fragmentation):** {n_no}",
        f"**FAIL_LD_mismatch (SuSiE non-convergence):** {n_fail}",
        f"**WARN_fragmentation_pattern (>=30 cs pairs but PP.H4 ~0):** {n_warn}",
        "",
        "## Per-locus table",
        "",
        "| Gene | abf | susie | LD QC | matched | cs_pq | cs_cad | pairs | max PP.H4 | Interpretation |",
        "|------|-----|-------|-------|---------|------:|-------:|------:|----------:|----------------|"
    ]
    sort_order = {"very_strong_susie": 0, "strong_susie": 1, "no_coloc_susie": 2, "FAIL_LD_mismatch": 3}
    df_s = df.with_columns(
        pl.col("decision_fixed").map_elements(lambda d: sort_order.get(d, 99), return_dtype=pl.Int64).alias("_o")
    ).sort(["_o", "gene"])
    for r in df_s.iter_rows(named=True):
        abf_pph4 = r.get("abf_pph4")
        abf_pph4_str = f"{abf_pph4:.3f}" if abf_pph4 is not None else "—"
        max_pp4 = r.get("max_pair_PP.H4")
        max_pp4_str = f"{max_pp4:.3f}" if max_pp4 is not None else "—"
        md.append(
            f"| **{r['gene']}** | "
            f"{r.get('abf_decision','—') or '—'} ({abf_pph4_str}) | "
            f"{r['decision_fixed']} | {r['ld_qc_status']} | "
            f"{r['n_matched'] or '—'} | {r['cs_pqtl'] or '—'} | {r['cs_cad'] or '—'} | "
            f"{r['cs_pairs'] or '—'} | "
            f"{max_pp4_str} | "
            f"{r['interpretation']} |"
        )
    OUT_MD.write_text("\n".join(md))
    print(f"Yazıldı:\n  {OUT}\n  {OUT_MD}")
    print()
    print(f"Counts: very_strong={n_vstrong}, strong={n_strong}, no_coloc={n_no}, "
          f"LD_FAIL={n_fail}, fragmentation_warn={n_warn}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
