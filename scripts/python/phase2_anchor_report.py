"""Clinical anchor + druggable_known recovery raporu."""
from __future__ import annotations

from pathlib import Path

import polars as pl
import yaml

ROOT = Path("/Users/apple/Desktop/gwas")
GENE_FDR = ROOT / "results/mr/phase2/cad_aragam2022_ukbppp_fdr_gene.tsv"
PARAMS = ROOT / "config/analysis_params.yml"
OUT_MD = ROOT / "results/mr/phase2/anchor_recovery_report.md"


def main() -> int:
    df = pl.read_csv(GENE_FDR, separator="\t")
    params = yaml.safe_load(PARAMS.read_text())
    anchors = params["clinical_anchor_policy"]["anchor_targets"]
    druggable = params["druggable_known_policy"]["targets"]

    md = []
    md.append("# Pre-specified anchor + druggable_known recovery raporu\n")
    md.append("Faz 2A proteome-wide cis-pQTL → Aragam 2022 CAD MR sonrası.\n")

    md.append("## 1. Validated clinical anchors (pipeline calibration)\n")
    md.append("Bu hedefler kalibrasyon ankrajıdır; **yeni keşif sayılmaz**.")
    md.append("Aşağıdaki tabloda beklenen yön + büyüklüğün doğru recovery'si pipeline'ın face validity'sini destekler.\n")
    md.append("| Gene | UniProt | Drug | OR (95% CI) | p | q | F | Yön gözlenen | Yön beklenen | Pass? |")
    md.append("|------|---------|------|-------------|---|---|---|--------------|--------------|-------|")
    for gene, spec in anchors.items():
        r = df.filter(pl.col("gene") == gene)
        drug = ",".join(spec.get("drug_examples", [])) if isinstance(spec.get("drug_examples"), list) else "?"
        if len(r) == 0:
            md.append(f"| {gene} | {spec.get('UniProt','?')} | {drug} | n/a (panelde yok veya OK değil) | — | — | — | — | {spec.get('expected_direction','?')[:40]} | ❌ |")
            continue
        r = r.row(0, named=True)
        beta_x = float(r["beta_x"])
        beta_y = float(r["beta_y"])
        observed_dir = "↑exposure→↑CAD" if (beta_y / beta_x) > 0 else "↑exposure→↓CAD"
        # Expected: PCSK9/LPA/F2R → higher_X_higher_CAD; IL6R → soluble→lower CAD; ASGR1 → context (LoF protective)
        if gene in ("PCSK9", "LPA", "F2R"):
            expected = "↑exposure→↑CAD"
            passed = (beta_y / beta_x) > 0
        elif gene == "IL6R":
            expected = "↑plasma sIL6R→↓CAD (shedding proxy)"
            passed = (beta_y / beta_x) < 0
        elif gene == "ASGR1":
            expected = "↑exposure→↑CAD (LoF protective)"
            passed = (beta_y / beta_x) > 0
        else:
            expected = "?"
            passed = None

        md.append(
            f"| **{gene}** | {r['uniprot']} | {drug} | "
            f"{r['OR']:.3f} ({r['OR_lci']:.3f}–{r['OR_uci']:.3f}) | "
            f"{r['wald_p']:.2e} | {r['q_bh_gene']:.2e} | {r['F_stat']:.0f} | "
            f"{observed_dir} | {expected} | {'✅' if passed else ('—' if passed is None else '❌')} |"
        )
    md.append("")

    md.append("## 2. Druggable known targets (cautious interpretation)\n")
    md.append("Approved drug var ama CAD-target claim'i henüz belirsiz. **Anchor sayılmazlar.**\n")
    md.append("| Gene | UniProt | Drug | OR (95% CI) | p | q | F | Pipeline yönü | Yorum |")
    md.append("|------|---------|------|-------------|---|---|---|---------------|-------|")
    for gene, spec in druggable.items():
        r = df.filter(pl.col("gene") == gene)
        drug = ",".join(spec.get("drug_examples", []))
        if len(r) == 0:
            md.append(f"| {gene} | ? | {drug} | n/a | — | — | — | — | — |")
            continue
        r = r.row(0, named=True)
        beta_x = float(r["beta_x"]); beta_y = float(r["beta_y"])
        observed_dir = "↑exposure→↑CAD" if (beta_y / beta_x) > 0 else "↑exposure→↓CAD"
        md.append(
            f"| {gene} | {r['uniprot']} | {drug} | "
            f"{r['OR']:.3f} ({r['OR_lci']:.3f}–{r['OR_uci']:.3f}) | "
            f"{r['wald_p']:.2e} | {r['q_bh_gene']:.2e} | {r['F_stat']:.0f} | "
            f"{observed_dir} | druggable_known; CAD claim belirsiz; literatür eşleşmesi gerekir |"
        )
    md.append("")
    md.append("## 3. Methods text (önerilen)\n")
    md.append('> "We pre-specified five clinical-anchor positive controls (PCSK9, LPA, IL6R, F2R/PAR1, ASGR1) selected for either approved/advanced cardiovascular pharmacology (PCSK9 mAbs/inclisiran, Lp(a) ASO, tocilizumab, vorapaxar, ASGR1-LoF clinical candidates) or robust prior MR/observational evidence. Recovery of expected directionality and effect magnitudes for these anchors served as face-validity calibration of variant harmonization, exposure scaling, allele orientation, and outcome extraction. Anchor targets were not counted as novel discoveries.')
    md.append('PDE5A was flagged as *druggable known* (sildenafil/tadalafil approved for non-cardiovascular indications). The MR direction was inverse to a naive PDE5-inhibition interpretation, and CAD-target validation in the literature is not established; this signal is reported with cautious interpretation rather than as a calibration anchor."')

    OUT_MD.write_text("\n".join(md))
    print("\n".join(md[:80]))
    print(f"\nYazıldı: {OUT_MD}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
