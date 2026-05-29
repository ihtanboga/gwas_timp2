"""Phase 4E: deCODE Ferkingstad 2021 cross-platform replication.

deCODE folder API:
  GET /s3/folder?token=<UUID>      → JSON file list
  GET /s3/download?token=<UUID>&filename=<KEY>  → file (inferred)

Strategy:
  1. Download the folder listing once (cache).
  2. Target gene list (Tier 1B candidates + anchors + clusters).
  3. For each gene, find the files whose filename contains it (aptamer-specific).
  4. Download the per-protein file (~950 MB) → unzip → lead variant lookup → clean up.
  5. Same direction + p<0.05 → cross-platform replication PASS.

Disk: files are downloaded, looked up, then deleted. Peak ~1 GB.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import io
import json
import os
import sys
import time
from pathlib import Path
from urllib.parse import quote

import polars as pl
import requests

ROOT = Path("/Users/apple/Desktop/gwas")
DECODE_TOKEN = os.environ.get("DECODE_TOKEN") or sys.exit("Set DECODE_TOKEN env var (deCODE folder UUID from https://www.decode.com/summarydata/)")
FOLDER_API = "https://download.decode.is/s3/folder"
DOWNLOAD_API = "https://download.decode.is/s3/download"
FILEINFO_API = "https://download.decode.is/s3/fileInfo"

DECODE_DIR = ROOT / "data/raw/decode"
DECODE_FOLDER_CACHE = ROOT / "data/metadata/decode_ferkingstad2021_folder.json"
GENE_FDR = ROOT / "results/mr/phase2/cad_aragam2022_ukbppp_fdr_gene.tsv"
OUT_TSV = ROOT / "results/replication/decode_replication.tsv"
OUT_MD = ROOT / "results/replication/decode_replication.md"

# the candidate list
TARGETS = [
    # 8 underexplored Tier 1B candidates
    "FES", "TGFB1", "FN1", "HYOU1", "TIMP2", "LMOD1", "COL6A3", "INHBC",
    # Borderline F
    "PECAM1",
    # Anchors
    "PCSK9", "LPA", "IL6R", "F2R", "ASGR1",
    # Canonical comparators
    "APOE", "ANGPTL4", "CELSR2", "FGF5", "GALNT2",
    # Clusters
    "C1S", "C1R", "FURIN", "SORT1", "VAMP5", "VAMP8",
    # No FinnGen
    "PDLIM7", "PDZK1",
]


def get_folder_listing() -> list[dict]:
    if DECODE_FOLDER_CACHE.exists() and DECODE_FOLDER_CACHE.stat().st_size > 1000:
        return json.loads(DECODE_FOLDER_CACHE.read_text())["files"]
    r = requests.get(FOLDER_API, params={"token": DECODE_TOKEN}, timeout=60)
    r.raise_for_status()
    data = r.json()
    DECODE_FOLDER_CACHE.parent.mkdir(parents=True, exist_ok=True)
    DECODE_FOLDER_CACHE.write_text(json.dumps(data, indent=2))
    print(f"Folder listing cached: {len(data['files'])} files")
    return data["files"]


def find_files_for_gene(files: list[dict], gene: str) -> list[dict]:
    """Filename pattern: <seqid1>_<seqid2>_<gene>_<altname>.txt.gz"""
    matches = []
    for f in files:
        key = f["Key"]
        # Parse: 10550_26_PCSK9_PCSK9.txt.gz
        parts = key.replace(".txt.gz", "").split("_")
        if len(parts) < 4:
            continue
        gene_in_file = parts[2]
        if gene_in_file == gene:
            matches.append({"key": key, "size": f["Size"]})
    return matches


def download_file(filename: str, out_path: Path) -> Path:
    if out_path.exists() and out_path.stat().st_size > 1_000_000:
        return out_path
    out_path.parent.mkdir(parents=True, exist_ok=True)
    print(f"  Downloading: {filename}", flush=True)
    t0 = time.time()
    with requests.get(DOWNLOAD_API,
                       params={"token": DECODE_TOKEN, "file": filename},
                       stream=True, timeout=600) as r:
        r.raise_for_status()
        with out_path.open("wb") as fh:
            for chunk in r.iter_content(1 << 20):
                fh.write(chunk)
    sz_mb = out_path.stat().st_size / 1e6
    print(f"  done {time.time() - t0:.0f}s, {sz_mb:.0f} MB")
    return out_path


def lookup_in_decode_file(gz_path: Path, chrom: str, pos_grch38: int,
                          ea: str, oa: str) -> dict | None:
    """deCODE format: tsv.gz with chr/pos/A1/A2/Beta/Pval/SE/etc.
    Stream + grep chr:pos.
    """
    with gzip.open(gz_path, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        # Find column indices (deCODE Ferkingstad format)
        # Common columns: Chrom, Pos, Name, rsids, effectAllele, otherAllele, Beta, Pval, ImpMAF, N, etc.
        col = {h: i for i, h in enumerate(header)}
        chrom_idx = col.get("Chrom", col.get("chr", col.get("CHROM")))
        pos_idx = col.get("Pos", col.get("pos", col.get("POS")))
        if chrom_idx is None or pos_idx is None:
            return {"error": f"unexpected_header: {header[:8]}"}
        chrom_str = str(chrom)
        if not chrom_str.startswith("chr"):
            chrom_match = ["chr" + chrom_str, chrom_str]
        else:
            chrom_match = [chrom_str, chrom_str.replace("chr", "")]
        for line in fh:
            cols = line.rstrip("\n").split("\t")
            if cols[chrom_idx] in chrom_match and cols[pos_idx] == str(pos_grch38):
                row = dict(zip(header, cols))
                return row
    return None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--targets", nargs="+", default=TARGETS)
    ap.add_argument("--keep-files", action="store_true")
    args = ap.parse_args()

    files = get_folder_listing()
    print(f"deCODE folder file count: {len(files)}\n")

    fdr = pl.read_csv(GENE_FDR, separator="\t")
    lead_info = {}
    for r in fdr.iter_rows(named=True):
        if r["gene"] in args.targets:
            lead_info[r["gene"]] = {
                "chr": str(r["chr"]),
                "pos_grch38": int(r["lead_pos_hg38"]),
                "pos_grch37": int(r["lead_pos_hg19"]),
                "effect_allele": r["effect_allele"],
                "other_allele": r["other_allele"],
                "beta_pqtl_ukbppp": float(r["beta_x"]),
                "beta_aragam_mr": float(r["beta_y"]),
                "lead_id": r["lead_id"],
            }
    print(f"Target count (found in FDR table): {len(lead_info)}")

    OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
    rows = []
    for gene, info in lead_info.items():
        print(f"\n=== {gene} ===")
        matches = find_files_for_gene(files, gene)
        if not matches:
            print(f"  no {gene} aptamer in deCODE")
            rows.append({"gene": gene, "status": "NOT_ON_DECODE_PANEL"})
            continue
        print(f"  {len(matches)} aptamer file(s): {[m['key'] for m in matches]}")

        for m in matches:
            fname = m["key"]
            fpath = DECODE_DIR / fname
            try:
                download_file(fname, fpath)
                # Header inspect on first download
                # deCODE Ferkingstad 2021 build = GRCh38 (lookup via lead_pos_hg38)
                row = lookup_in_decode_file(fpath, info["chr"], info["pos_grch38"],
                                             info["effect_allele"], info["other_allele"])
                # If not found, try GRCh37 (some files use hg19)
                if row is None or "error" in (row or {}):
                    row37 = lookup_in_decode_file(fpath, info["chr"], info["pos_grch37"],
                                                   info["effect_allele"], info["other_allele"])
                    if row37 and "error" not in row37:
                        row = row37
                        print(f"  matched on GRCh37 pos")
                if not row or "error" in row:
                    rows.append({"gene": gene, "aptamer": fname, "status": "VARIANT_NOT_FOUND",
                                  "header_error": row.get("error") if row else ""})
                    print(f"  variant not found")
                else:
                    # deCODE Beta direction depends on effectAllele vs otherAllele match
                    decode_ea = (row.get("effectAllele") or row.get("EA") or "").upper()
                    decode_oa = (row.get("otherAllele") or row.get("OA") or "").upper()
                    decode_beta = float(row.get("Beta") or row.get("beta") or row.get("BETA") or 0)
                    decode_p = float(row.get("Pval") or row.get("P") or row.get("p") or 1)
                    decode_se = float(row.get("SE") or row.get("se") or 0)
                    if decode_ea == info["effect_allele"].upper():
                        sign = 1.0
                    elif decode_oa == info["effect_allele"].upper():
                        sign = -1.0
                    else:
                        rows.append({"gene": gene, "aptamer": fname, "status": "ALLELE_MISMATCH",
                                      "decode_ea": decode_ea, "ukbppp_ea": info["effect_allele"]})
                        continue
                    decode_beta_aligned = decode_beta * sign
                    # cross-platform replication: same direction (same sign as UKB-PPP β_x)
                    same_dir = (decode_beta_aligned * info["beta_pqtl_ukbppp"]) > 0
                    rows.append({
                        "gene": gene, "aptamer": fname, "status": "OK",
                        "decode_beta_aligned": decode_beta_aligned,
                        "decode_se": decode_se, "decode_p": decode_p,
                        "ukbppp_beta": info["beta_pqtl_ukbppp"],
                        "same_direction_as_ukbppp": same_dir,
                        "p_lt_0.05": decode_p < 0.05,
                        "cross_platform_pass": same_dir and decode_p < 0.05,
                    })
                    print(f"  decode β={decode_beta_aligned:+.4f}  p={decode_p:.2e}  same_dir={same_dir}  pass={same_dir and decode_p<0.05}")
            except Exception as e:
                rows.append({"gene": gene, "aptamer": fname, "status": f"ERROR: {type(e).__name__}: {str(e)[:100]}"})
                print(f"  ERROR: {e}")
            finally:
                if not args.keep_files and fpath.exists():
                    fpath.unlink()

    df = pl.DataFrame(rows)
    df.write_csv(OUT_TSV, separator="\t")

    # MD summary
    md = ["# Phase 4E — deCODE Ferkingstad 2021 cross-platform replication\n",
          "**Cross-platform pass:** same direction as UKB-PPP Olink + deCODE p<0.05.\n"]
    n_ok = sum(1 for r in rows if r.get("status") == "OK")
    n_pass = sum(1 for r in rows if r.get("cross_platform_pass") is True)
    md.append(f"- Targets tested: {len(lead_info)}")
    md.append(f"- Aptamers found in deCODE (OK lookup): {n_ok}")
    md.append(f"- Cross-platform PASS (same_dir + p<0.05): {n_pass}")
    md.append("")
    md.append("| Gene | Aptamer | β UKB-PPP | β deCODE (aligned) | deCODE p | Same dir? | p<0.05? | PASS? |")
    md.append("|------|---------|----------:|-------------------:|---------:|:---------:|:-------:|:-----:|")
    for r in rows:
        if r.get("status") != "OK":
            md.append(f"| {r['gene']} | {r.get('aptamer','—')[:40]} | — | — | — | — | — | {r.get('status','')[:30]} |")
            continue
        md.append(
            f"| **{r['gene']}** | {r['aptamer'][:40]} | "
            f"{r['ukbppp_beta']:+.3f} | {r['decode_beta_aligned']:+.3f} | "
            f"{r['decode_p']:.2e} | "
            f"{'✅' if r['same_direction_as_ukbppp'] else '❌'} | "
            f"{'✅' if r['p_lt_0.05'] else '❌'} | "
            f"{'**✅ PASS**' if r['cross_platform_pass'] else '—'} |"
        )
    OUT_MD.write_text("\n".join(md))
    print(f"\nSummary: {OUT_TSV}\n        {OUT_MD}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
