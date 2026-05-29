"""v0.3 — deCODE replication accounting (gene-level vs aptamer-level was separated).

3.3 requirement: gene-level numbers in the manuscript main text; aptamer-level in the supplement.
"""
from __future__ import annotations

from pathlib import Path

import polars as pl

ROOT = Path("/Users/apple/Desktop/gwas")
DECODE = ROOT / "results/replication/decode_replication.tsv"
MANUAL_FIX = ROOT / "results/replication/decode/decode_manual_fix_v0.3.tsv"
OUT_DIR = ROOT / "results/replication/decode"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def main() -> int:
    df = pl.read_csv(DECODE, separator="\t", infer_schema_length=10000)
    if MANUAL_FIX.exists():
        mfix = pl.read_csv(MANUAL_FIX, separator="\t", infer_schema_length=10000)
        # Merge mfix results into df — override on gene+aptamer
        # In effect, replace the ALLELE_MISMATCH rows in df with mfix
        for r in mfix.iter_rows(named=True):
            mask = (pl.col("gene") == r["gene"]) & (pl.col("aptamer") == r["aptamer"])
            # Status update
            df = df.with_columns(
                pl.when(mask).then(pl.lit(r["status"])).otherwise(pl.col("status")).alias("status")
            )

    # ============ APTAMER-LEVEL ============
    apt_pass = df.filter(pl.col("cross_platform_pass").cast(pl.Utf8).str.to_lowercase() == "true")
    apt_ok_no_pass = df.filter(
        (pl.col("status") == "OK") & ~pl.col("cross_platform_pass").cast(pl.Utf8).str.to_lowercase().eq("true")
    )
    apt_total = df.filter(pl.col("aptamer").is_not_null() & (pl.col("aptamer") != ""))
    apt_failed_harm = df.filter(
        pl.col("status").cast(pl.Utf8).str.contains("ALLELE_MISMATCH|STRUCTURALLY_COMPLEX")
    )

    aptamer_acc = pl.DataFrame([{
        "n_aptamers_evaluated": len(apt_total),
        "n_aptamers_pass": len(apt_pass),
        "n_aptamers_ok_no_pass": len(apt_ok_no_pass),
        "n_aptamers_failed_harmonization": len(apt_failed_harm),
    }])

    # ============ GENE-LEVEL ============
    # Per gene: PASS if at least 1 aptamer is cross-platform PASS,
    # otherwise OK_no_pass / NOT_ON_PANEL / ALLELE_MISMATCH / STRUCTURALLY_COMPLEX
    gene_rows = []
    for gene in sorted(set(df["gene"].to_list())):
        sub = df.filter(pl.col("gene") == gene)
        statuses = set(sub["status"].to_list())
        any_pass = any(str(s).lower() == "true" for s in sub["cross_platform_pass"].to_list() if s is not None)
        if any_pass:
            d = "PASS"
        elif "OK" in statuses:
            d = "OK_no_pass"
        elif "OK_manual_fix" in statuses:
            d = "OK_no_pass"
        elif any("STRUCTURALLY_COMPLEX" in str(s) for s in statuses):
            d = "structurally_complex_unresolved"
        elif "NOT_ON_DECODE_PANEL" in statuses:
            d = "NOT_ON_PANEL"
        elif any("ALLELE_MISMATCH" in str(s) for s in statuses):
            d = "ALLELE_MISMATCH_unresolved"
        else:
            d = list(statuses)[0] if statuses else "unknown"
        gene_rows.append({"gene": gene, "decode_gene_status": d, "n_aptamers": len(sub)})
    gene_df = pl.DataFrame(gene_rows)

    n_genes = len(gene_df)
    n_pass = len(gene_df.filter(pl.col("decode_gene_status") == "PASS"))
    n_okno = len(gene_df.filter(pl.col("decode_gene_status") == "OK_no_pass"))
    n_npanel = len(gene_df.filter(pl.col("decode_gene_status") == "NOT_ON_PANEL"))
    n_unres = len(gene_df.filter(pl.col("decode_gene_status").str.contains("unresolved")))
    n_test = n_genes - n_npanel  # testable = total minus not on panel

    gene_acc = pl.DataFrame([{
        "n_genes_evaluated": n_genes,
        "n_genes_testable": n_test,
        "n_genes_pass": n_pass,
        "n_genes_ok_no_pass": n_okno,
        "n_genes_not_on_panel": n_npanel,
        "n_genes_allele_or_complex_unresolved": n_unres,
    }])

    # Combined accounting
    accounting = pl.concat([
        gene_acc.transpose(include_header=True, header_name="step", column_names=["n"]),
        aptamer_acc.transpose(include_header=True, header_name="step", column_names=["n"]),
    ])
    accounting.write_csv(OUT_DIR / "decode_replication_accounting.tsv", separator="\t")

    gene_df.write_csv(OUT_DIR / "decode_replication_gene_level.tsv", separator="\t")
    df.select([
        c for c in df.columns if c not in ("strand_flipped",)
    ]).write_csv(OUT_DIR / "decode_replication_aptamer_level.tsv", separator="\t")

    print("Gene-level:")
    print(gene_acc.transpose(include_header=True, header_name="step", column_names=["n"]))
    print()
    print("Aptamer-level:")
    print(aptamer_acc.transpose(include_header=True, header_name="step", column_names=["n"]))
    print()
    print("Gene-level statuses:")
    print(gene_df.group_by("decode_gene_status").len().sort("len", descending=True))

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
