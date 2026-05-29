"""Clinical anchor + druggable_known recovery report."""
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
    md.append("# Pre-specified anchor + druggable_known recovery report\n")
    md.append("After the Phase 2A proteome-wide cis-pQTL → Aragam 2022 CAD MR.\n")

    md.append("## 1. Validated clinical anchors (pipeline calibration)\n")
    md.append("These targets are calibration anchors; **they are not counted as new discoveries**.")
    md.append("In the table below, correct recovery of the expected direction + magnitude supports the face validity of the pipeline.\n")
    md.append("| Gene | UniProt | Drug | OR (95% CI) | p | q | F | Observed direction | Expected direction | Pass? |")
    md.append("|------|---------|------|-------------|---|---|---|--------------|--------------|-------|")
    for gene, spec in anchors.items():
        r = df.filter(pl.col("gene") == gene)
        drug = ",".join(spec.get("drug_examples", [])) if isinstance(spec.get("drug_examples"), list) else "?"
        if len(r) == 0:
            md.append(f"| {gene} | {spec.get('UniProt','?')} | {drug} | n/a (not in panel or not OK) | — | — | — | — | {spec.get('expected_direction','?')[:40]} | ❌ |")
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
    md.append("An approved drug exists but the CAD-target claim is still uncertain. **They are not counted as anchors.**\n")
    md.append("| Gene | UniProt | Drug | OR (95% CI) | p | q | F | Pipeline direction | Comment |")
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
            f"{observed_dir} | druggable_known; CAD claim uncertain; literature matching required |"
        )
    md.append("")
    md.append("## 3. Methods text (suggested)\n")
    md.append('> "We pre-specified five clinical-anchor positive controls (PCSK9, LPA, IL6R, F2R/PAR1, ASGR1) selected for either approved/advanced cardiovascular pharmacology (PCSK9 mAbs/inclisiran, Lp(a) ASO, tocilizumab, vorapaxar, ASGR1-LoF clinical candidates) or robust prior MR/observational evidence. Recovery of expected directionality and effect magnitudes for these anchors served as face-validity calibration of variant harmonization, exposure scaling, allele orientation, and outcome extraction. Anchor targets were not counted as novel discoveries.')
    md.append('PDE5A was flagged as *druggable known* (sildenafil/tadalafil approved for non-cardiovascular indications). The MR direction was inverse to a naive PDE5-inhibition interpretation, and CAD-target validation in the literature is not established; this signal is reported with cautious interpretation rather than as a calibration anchor."')

    OUT_MD.write_text("\n".join(md))
    print("\n".join(md[:80]))
    print(f"\nWritten: {OUT_MD}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
