"""Phase 4G: eQTLGen Phase I (whole blood) cis-eQTL support.

For Tier 1B candidates:
  - Is there a positive cis-eQTL at the same SNP?
  - Is the direction correct? (usually ↑expression → ↑protein concordance, but it can be inverse — flag)

eQTLGen columns:
  Pvalue, SNP, SNPChr, SNPPos, AssessedAllele, OtherAllele, Zscore,
  Gene, GeneSymbol, GeneChr, GenePos, NrCohorts, NrSamples, FDR, BonferroniP
Build: GRCh37
"""
from __future__ import annotations

import gzip
import sys
from pathlib import Path

import duckdb
import polars as pl

ROOT = Path("/Users/apple/Desktop/gwas")
EQTLGEN_GZ = ROOT / "data/raw/eqtlgen/cis-eQTLsFDR0.05.txt.gz"
EQTLGEN_DB = ROOT / "data/metadata/eqtlgen_lookup.duckdb"
GENE_FDR = ROOT / "results/mr/phase2/cad_aragam2022_ukbppp_fdr_gene.tsv"
OUT_TSV = ROOT / "results/replication/eqtlgen_support.tsv"
OUT_MD = ROOT / "results/replication/eqtlgen_support.md"

TARGETS = [
    "FES", "TGFB1", "FN1", "HYOU1", "TIMP2", "LMOD1", "COL6A3", "INHBC",
    "PECAM1", "PCSK9", "LPA", "IL6R", "F2R", "ASGR1",
    "APOE", "ANGPTL4", "CELSR2", "FGF5", "GALNT2",
    "C1S", "C1R", "FURIN", "SORT1", "VAMP5", "VAMP8",
    "PDLIM7", "PDZK1",
]


def build_index() -> Path:
    if EQTLGEN_DB.exists() and EQTLGEN_DB.stat().st_size > 1_000_000:
        return EQTLGEN_DB
    EQTLGEN_DB.parent.mkdir(parents=True, exist_ok=True)
    print(f"Building DuckDB index: {EQTLGEN_DB}", flush=True)
    con = duckdb.connect(str(EQTLGEN_DB))
    con.execute(f"""
        CREATE TABLE eqtlgen AS
        SELECT
            SNP AS rsid,
            CAST(SNPChr AS INTEGER) AS chr,
            CAST(SNPPos AS INTEGER) AS pos_grch37,
            UPPER(AssessedAllele) AS effect_allele,
            UPPER(OtherAllele) AS other_allele,
            CAST(Zscore AS DOUBLE) AS z,
            Gene AS ensembl_gene,
            GeneSymbol AS gene_symbol,
            CAST(NrSamples AS INTEGER) AS n,
            CAST(Pvalue AS DOUBLE) AS p,
            CAST(FDR AS DOUBLE) AS fdr
        FROM read_csv_auto('{EQTLGEN_GZ}', delim='\t', header=true);
    """)
    con.execute("CREATE INDEX idx_chr_pos ON eqtlgen(chr, pos_grch37)")
    con.execute("CREATE INDEX idx_gene ON eqtlgen(gene_symbol)")
    n = con.sql("SELECT COUNT(*) FROM eqtlgen").fetchone()[0]
    con.close()
    print(f"  loaded {n:,} significant cis-eQTL")
    return EQTLGEN_DB


def main() -> int:
    build_index()
    con = duckdb.connect(str(EQTLGEN_DB), read_only=True)
    fdr = pl.read_csv(GENE_FDR, separator="\t")
    targets = [t for t in TARGETS if t in fdr["gene"].to_list()]
    print(f"Targets: {len(targets)}")

    rows = []
    for gene in targets:
        r = fdr.filter(pl.col("gene") == gene).row(0, named=True)
        chrom = int(r["chr"])
        pos37 = int(r["lead_pos_hg19"])
        ea = r["effect_allele"].upper()
        oa = r["other_allele"].upper()
        beta_pqtl = float(r["beta_x"])

        # eQTLGen lookup: cis-eQTL at the same SNP for this gene
        eq = con.execute(
            """SELECT * FROM eqtlgen
               WHERE chr = ? AND pos_grch37 = ? AND gene_symbol = ?
               LIMIT 1""",
            [chrom, pos37, gene],
        ).fetchone()
        out = {
            "gene": gene,
            "lead_chr": chrom, "lead_pos_hg19": pos37,
            "ukbppp_ea": ea, "ukbppp_beta": beta_pqtl,
        }
        if eq is None:
            # Is there a cis-eQTL for a different gene at the same position? (multi-gene locus)
            any_eq = con.execute(
                """SELECT gene_symbol, z, p, fdr FROM eqtlgen
                   WHERE chr = ? AND pos_grch37 = ?
                   ORDER BY p LIMIT 5""",
                [chrom, pos37],
            ).fetchall()
            if any_eq:
                out["status"] = "NO_EQTL_FOR_THIS_GENE_BUT_LOCUS_HAS_OTHER"
                out["other_genes_at_locus"] = ";".join(f"{g[0]}(z={g[1]:.1f})" for g in any_eq[:3])
            else:
                out["status"] = "NO_EQTL_AT_THIS_VARIANT"
        else:
            cols = [d[0] for d in con.description]
            rec = dict(zip(cols, eq))
            # Allele align
            if rec["effect_allele"] == ea:
                sign = 1.0
            elif rec["other_allele"] == ea:
                sign = -1.0
            else:
                out["status"] = f"ALLELE_MISMATCH ({rec['effect_allele']}/{rec['other_allele']} vs ukbppp {ea}/{oa})"
                rows.append(out); continue
            z_aligned = rec["z"] * sign
            same_dir = (z_aligned * beta_pqtl) > 0
            out["status"] = "OK"
            out.update({
                "eqtlgen_z_aligned": z_aligned,
                "eqtlgen_p": rec["p"],
                "eqtlgen_fdr": rec["fdr"],
                "eqtlgen_n": rec["n"],
                "ensembl_gene": rec["ensembl_gene"],
                "same_direction_protein_mrna": same_dir,
                "interpretation": "↑pQTL & ↑mRNA concordant" if same_dir else "↑pQTL & ↓mRNA inverse (post-translational?)",
            })
        rows.append(out)

    df = pl.DataFrame(rows)
    OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
    df.write_csv(OUT_TSV, separator="\t")

    # Markdown
    md = ["# Phase 4G — eQTLGen cis-eQTL support (whole blood)\n",
          "**eQTLGen Phase I (FDR<0.05) cis-eQTL support at the same lead-variant position.**",
          "Same direction (z × β_pQTL > 0): ↑mRNA → ↑protein concordance.",
          "Inverse direction: hint of post-translational regulation or assay artefact.\n"]
    n_ok = sum(1 for r in rows if r.get("status") == "OK")
    n_concord = sum(1 for r in rows if r.get("same_direction_protein_mrna") is True)
    md.append(f"- Targets tested: {len(rows)}")
    md.append(f"- eQTL found: {n_ok}")
    md.append(f"- Concordant direction (mRNA–protein): {n_concord}")
    md.append("")
    md.append("| Gene | eQTL z | eQTL p | FDR | N | Concordant? | Comment |")
    md.append("|------|-------:|-------:|----:|--:|:-----------:|-------|")
    for r in rows:
        if r.get("status") != "OK":
            md.append(f"| {r['gene']} | — | — | — | — | — | {r.get('status','')[:60]} |")
            continue
        md.append(
            f"| **{r['gene']}** | {r['eqtlgen_z_aligned']:+.1f} | {r['eqtlgen_p']:.2e} | "
            f"{r['eqtlgen_fdr']:.2e} | {r['eqtlgen_n']:,} | "
            f"{'✅' if r['same_direction_protein_mrna'] else '❌'} | "
            f"{r['interpretation']} |"
        )
    OUT_MD.write_text("\n".join(md))
    print(f"\nSummary: {OUT_TSV}\n        {OUT_MD}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
