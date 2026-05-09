"""Header dump + column auto-detection for arbitrary GWAS summary statistics.

Usage:
    python parse_sumstats.py --file path.tsv.gz --source ukbppp_pqtl

Prints suggested mapping vs config/column_maps.yml and writes
data/metadata/<source>__<basename>.header.json.
"""
from __future__ import annotations

import argparse
import gzip
import json
import sys
from pathlib import Path

import yaml


CANDIDATE_COLS = {
    "variant_id": ["variant_id", "ID", "MarkerName", "SNPID", "Name"],
    "rsid": ["rsid", "rsids", "SNP", "rs_id", "RSID"],
    "chromosome": ["chromosome", "chr", "CHR", "CHROM", "Chrom", "SNPChr"],
    "position": ["position", "bp", "BP", "GENPOS", "Pos", "pos", "SNPPos"],
    "effect_allele": ["effect_allele", "ALLELE1", "A1", "effectAllele", "AssessedAllele", "alt"],
    "other_allele": ["other_allele", "ALLELE0", "A2", "otherAllele", "OtherAllele", "ref"],
    "eaf": ["eaf", "A1FREQ", "FRQ", "ImpMAF", "freq", "maf"],
    "beta": ["beta", "BETA", "logOR", "Beta", "slope", "Effect"],
    "se": ["se", "SE", "se_gc", "slope_se", "StdErr"],
    "p": ["p", "P", "pval", "Pval", "p_dgc", "pval_nominal", "Pvalue", "P-value"],
    "n_total": ["n_total", "N", "NrSamples", "TotalSampleSize"],
    "n_case": ["n_case", "ncase"],
    "n_control": ["n_control", "ncontrol"],
    "imputation_info": ["INFO", "info", "rsq"],
}


def open_text(path: Path):
    if str(path).endswith((".gz", ".bgz")):
        return gzip.open(path, "rt")
    return open(path, "rt")


def detect(header: list[str]) -> dict[str, str | None]:
    lower = {h.lower(): h for h in header}
    out: dict[str, str | None] = {}
    for std, cands in CANDIDATE_COLS.items():
        out[std] = next((lower[c.lower()] for c in cands if c.lower() in lower), None)
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--file", required=True)
    ap.add_argument("--source", required=True)
    ap.add_argument("--out-dir", default="data/metadata")
    args = ap.parse_args()

    fp = Path(args.file)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    with open_text(fp) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        sample = [fh.readline().rstrip("\n").split("\t") for _ in range(3)]

    suggested = detect(header)
    payload = {
        "source": args.source,
        "file": str(fp),
        "header": header,
        "sample_rows": sample,
        "suggested_mapping": suggested,
    }
    out = out_dir / f"{args.source}__{fp.name}.header.json"
    out.write_text(json.dumps(payload, indent=2))
    print(json.dumps(payload, indent=2))
    print(f"\nWrote {out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
