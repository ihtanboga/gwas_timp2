"""Phase 4D: FinnGen R12 I9_CHD/I9_MI_STRICT/I9_IHD replication.

Plan:
  1. HTTPS download by endpoint from the manifest (~500 MB / endpoint).
  2. DuckDB index (chr, pos_grch38, ea, oa).  FinnGen R12 = GRCh38.
  3. Lead variant lookup for 17 coloc-pass + 5 anchor.
  4. Same direction + p<0.05 → Tier 1B approval (D012).
"""
from __future__ import annotations

import argparse
import gzip
import io
import os
import sys
import time
from pathlib import Path

import duckdb
import polars as pl
import requests

ROOT = Path("/Users/apple/Desktop/gwas")
MANIFEST = ROOT / "data/raw/finngen/finngen_R12_manifest.tsv"
DOWNLOAD_DIR = ROOT / "data/raw/finngen/sumstats"
DB_DIR = ROOT / "data/metadata/finngen_indices"
ABF_SUMMARY = ROOT / "results/coloc/cad_coloc_summary.tsv"
GENE_FDR = ROOT / "results/mr/phase2/cad_aragam2022_ukbppp_fdr_gene.tsv"
OUT_TSV = ROOT / "results/replication/finngen_replication.tsv"
OUT_MD = ROOT / "results/replication/finngen_replication.md"

ENDPOINTS = ["I9_CHD", "I9_MI_STRICT", "I9_IHD"]
ANCHOR_GENES = ["PCSK9", "LPA", "IL6R", "F2R", "ASGR1"]


def download_endpoint(phenocode: str, manifest_df: pl.DataFrame) -> Path:
    row = manifest_df.filter(pl.col("phenocode") == phenocode)
    if len(row) == 0:
        raise RuntimeError(f"{phenocode} not in manifest")
    url = row[0, "path_https"]
    DOWNLOAD_DIR.mkdir(parents=True, exist_ok=True)
    fname = DOWNLOAD_DIR / f"finngen_R12_{phenocode}.gz"
    if fname.exists() and fname.stat().st_size > 1_000_000:
        return fname
    print(f"Downloading: {url}", flush=True)
    t0 = time.time()
    with requests.get(url, stream=True, timeout=300) as r:
        r.raise_for_status()
        with fname.open("wb") as fh:
            for chunk in r.iter_content(1 << 20):
                fh.write(chunk)
    print(f"  done {time.time() - t0:.0f}s, {fname.stat().st_size/1e6:.0f} MB")
    return fname


def build_index(phenocode: str, gz_path: Path) -> Path:
    DB_DIR.mkdir(parents=True, exist_ok=True)
    db_path = DB_DIR / f"finngen_R12_{phenocode}.duckdb"
    if db_path.exists() and db_path.stat().st_size > 1_000_000:
        return db_path
    print(f"DB index: {db_path}", flush=True)
    t0 = time.time()
    # FinnGen R12 sumstats column layout: #chrom, pos, ref, alt, rsids, nearest_genes, pval, mlogp, beta, sebeta, af_alt, af_alt_cases, af_alt_controls
    con = duckdb.connect(str(db_path))
    con.execute(f"""
        CREATE TABLE finngen AS
        SELECT
            "#chrom" AS chrom,
            CAST(pos AS INTEGER) AS pos_grch38,
            UPPER(ref) AS ref,
            UPPER(alt) AS alt,
            rsids,
            CAST(pval AS DOUBLE) AS p,
            CAST(beta AS DOUBLE) AS beta,
            CAST(sebeta AS DOUBLE) AS se,
            CAST(af_alt AS DOUBLE) AS af_alt
        FROM read_csv_auto('{gz_path}', delim='\t', header=true,
                           types={{'pos':'INTEGER'}});
    """)
    con.execute("CREATE INDEX idx_chr_pos ON finngen(chrom, pos_grch38)")
    n = con.sql("SELECT COUNT(*) FROM finngen").fetchone()[0]
    con.close()
    print(f"  loaded {n:,} rows ({time.time() - t0:.0f}s)")
    return db_path


def lookup_variant(con, chrom: str, pos_grch38: int, ea: str, oa: str) -> dict | None:
    """FinnGen GRCh38; allele match either direction."""
    row = con.execute("""
        SELECT chrom, pos_grch38, ref, alt, rsids, p, beta, se, af_alt
        FROM finngen WHERE chrom = ? AND pos_grch38 = ? AND
            ((UPPER(ref) = ? AND UPPER(alt) = ?) OR (UPPER(ref) = ? AND UPPER(alt) = ?))
        LIMIT 1
    """, [str(chrom), pos_grch38, oa.upper(), ea.upper(), ea.upper(), oa.upper()]).fetchone()
    if not row:
        return None
    cols = [d[0] for d in con.description]
    rec = dict(zip(cols, row))
    # FinnGen alt = effect; match against our ea, flip if needed
    if rec["alt"] == ea.upper() and rec["ref"] == oa.upper():
        rec["sign"] = 1.0
    elif rec["alt"] == oa.upper() and rec["ref"] == ea.upper():
        rec["sign"] = -1.0
    else:
        return None
    return rec


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-download", action="store_true")
    ap.add_argument("--endpoints", nargs="+", default=ENDPOINTS)
    args = ap.parse_args()

    # Read manifest
    mf = pl.read_csv(MANIFEST, separator="\t")

    # Coloc-pass + anchor genes
    abf = pl.read_csv(ABF_SUMMARY, separator="\t")
    fdr = pl.read_csv(GENE_FDR, separator="\t")
    coloc_pass = abf.filter(pl.col("decision").is_in(["strong","very_strong"]))["gene"].to_list()
    targets = sorted(set(coloc_pass) | set(ANCHOR_GENES))
    print(f"Number of replication targets: {len(targets)}")
    print(f"  Coloc-pass: {len(coloc_pass)}")
    print(f"  Anchor: {ANCHOR_GENES}")
    print(f"  Total unique: {targets}\n")

    # Lead variant info from gene-level FDR
    lead_info = {}
    for r in fdr.iter_rows(named=True):
        if r["gene"] in targets:
            lead_info[r["gene"]] = {
                "chr": str(r["chr"]),
                "pos_grch38": int(r["lead_pos_hg38"]),
                "pos_grch37": int(r["lead_pos_hg19"]),
                "effect_allele": r["effect_allele"],
                "other_allele": r["other_allele"],
                "beta_pqtl": float(r["beta_x"]),
                "beta_aragam": float(r["beta_y"]),
                "wald_p": float(r["wald_p"]),
                "OR": float(r["OR"]),
                "lead_id": r["lead_id"],
            }

    # Download + index endpoints
    db_paths = {}
    for ep in args.endpoints:
        if not args.skip_download:
            download_endpoint(ep, mf)
        gz_path = DOWNLOAD_DIR / f"finngen_R12_{ep}.gz"
        if not gz_path.exists():
            print(f"⚠️  {ep} file missing, skipped")
            continue
        db_paths[ep] = build_index(ep, gz_path)

    # Lookup
    rows = []
    for ep, db_path in db_paths.items():
        con = duckdb.connect(str(db_path), read_only=True)
        for gene, info in lead_info.items():
            r = lookup_variant(con, info["chr"], info["pos_grch38"], info["effect_allele"], info["other_allele"])
            if r is None:
                rows.append({"gene": gene, "endpoint": ep, "status": "NOT_FOUND",
                             "lead_id": info["lead_id"]})
                continue
            beta_finngen = r["beta"] * r["sign"]
            # Direction match: is the beta_finngen direction the same as the MR exposure → outcome predicted direction?
            # MR direction: ↑exposure → CAD effect = sign(beta_pqtl × beta_aragam)
            # FinnGen test: same direction?
            mr_dir = (info["beta_pqtl"] * info["beta_aragam"])
            same_dir = (beta_finngen / info["beta_pqtl"]) * mr_dir > 0  # crude check
            # more accurate: divide finngen beta_y by pqtl beta_x → MR predicted effect direction
            wald_finngen = beta_finngen / info["beta_pqtl"]
            wald_mr = info["beta_aragam"] / info["beta_pqtl"]
            same_dir = (wald_finngen * wald_mr) > 0
            rows.append({
                "gene": gene, "endpoint": ep, "status": "OK",
                "lead_id": info["lead_id"], "rsid": r.get("rsids", ""),
                "beta_finngen": beta_finngen, "se_finngen": r["se"], "p_finngen": r["p"],
                "beta_pqtl": info["beta_pqtl"], "beta_aragam_mr": info["beta_aragam"],
                "wald_finngen_proxy": wald_finngen,
                "wald_mr_aragam_proxy": wald_mr,
                "same_direction": same_dir,
                "p_lt_0.05": r["p"] < 0.05,
                "tier1B_pass": same_dir and r["p"] < 0.05,
            })
        con.close()

    if not rows:
        print("⚠️ No results")
        return 1

    df = pl.DataFrame(rows)
    OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
    df.write_csv(OUT_TSV, separator="\t")

    # MD summary
    md = [
        "# Phase 4D — FinnGen R12 replication",
        "",
        f"**Endpoints:** {', '.join(args.endpoints)}",
        f"**Number of targets:** {len(lead_info)}",
        "",
        "Same direction + p<0.05 → Tier 1B approval (rule D012).",
        "",
    ]
    for ep in args.endpoints:
        sub = df.filter((pl.col("endpoint") == ep) & (pl.col("status") == "OK"))
        n_ok = len(sub)
        n_pass = len(sub.filter(pl.col("tier1B_pass")))
        md.append(f"## {ep} (n_lookup={n_ok}, Tier 1B pass={n_pass})")
        md.append("")
        md.append("| Gene | rsid | β_finngen | p_finngen | Same dir? | p<0.05? | Tier 1B? |")
        md.append("|------|------|----------:|----------:|:---------:|:-------:|:--------:|")
        for r in sub.sort("p_finngen").iter_rows(named=True):
            md.append(
                f"| **{r['gene']}** | {r['rsid'][:30]} | {r['beta_finngen']:+.4f} | {r['p_finngen']:.2e} | "
                f"{'✅' if r['same_direction'] else '❌'} | "
                f"{'✅' if r['p_lt_0.05'] else '❌'} | "
                f"{'**✅ PASS**' if r['tier1B_pass'] else '—'} |"
            )
        md.append("")
    OUT_MD.write_text("\n".join(md))
    print(f"\nSummary: {OUT_TSV}\n        {OUT_MD}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
