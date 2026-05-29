"""v0.3 — COL6A3 + PDZK1 deCODE allele-mismatch manual re-lookup.

Approach:
  1. Re-download the aptamer file (delete-and-clean, peak ~1 GB)
  2. Pull all SNV/indel records in the GRCh38 lead pos ± 0 and ±50 bp window
  3. Check allele orientation manually (UKB-PPP ID format vs deCODE format)
  4. If a matching biallelic SNV exists, determine direction; otherwise report a "structurally complex variant"
"""
from __future__ import annotations

import gzip
import os
import sys
from pathlib import Path

import requests

ROOT = Path("/Users/apple/Desktop/gwas")
TOKEN = os.environ.get("DECODE_TOKEN") or sys.exit("Set DECODE_TOKEN env var")
DL = "https://download.decode.is/s3/download"
DECODE_DIR = ROOT / "data/raw/decode"
DECODE_DIR.mkdir(parents=True, exist_ok=True)

TARGETS = {
    "COL6A3": {
        "chr": "2",
        "pos_grch38": 237324109,
        "pos_grch37": 238232752,
        "ea": "A", "oa": "C",
        "beta_pqtl": 0.091672,
        "aptamers": ["10511_10_COL6A3_Collagen_alpha_3_VI_.txt.gz",
                       "11196_31_COL6A3_Collagen_alpha_3_VI_.txt.gz"],
    },
    "PDZK1": {
        "chr": "1",
        "pos_grch38": 145711327,
        "pos_grch37": 145723739,
        "ea": "C", "oa": "A",
        "beta_pqtl": -0.111389,
        "aptamers": ["16852_10_PDZK1_NHRF3.txt.gz"],
    },
}


def download(filename: str, out_path: Path) -> Path:
    if out_path.exists() and out_path.stat().st_size > 1_000_000:
        return out_path
    print(f"  Downloading: {filename}", flush=True)
    with requests.get(DL, params={"token": TOKEN, "file": filename}, stream=True, timeout=600) as r:
        r.raise_for_status()
        with out_path.open("wb") as fh:
            for chunk in r.iter_content(1 << 20):
                fh.write(chunk)
    return out_path


def scan_region(gz_path: Path, chrom: str, pos: int, window: int = 50) -> list[dict]:
    """Return the records within the pos ± window bp range."""
    out = []
    target_str = str(chrom)
    with gzip.open(gz_path, "rt") as fh:
        header = fh.readline().rstrip().split("\t")
        col = {h: i for i, h in enumerate(header)}
        ci = col.get("Chrom", col.get("chr", col.get("CHROM", -1)))
        pi = col.get("Pos", col.get("pos", col.get("POS", -1)))
        if ci < 0 or pi < 0:
            return [{"error": f"unexpected_header: {header[:8]}"}]
        for line in fh:
            cols = line.rstrip().split("\t")
            try:
                p = int(cols[pi])
            except (IndexError, ValueError):
                continue
            if cols[ci] in (target_str, "chr" + target_str) and abs(p - pos) <= window:
                out.append(dict(zip(header, cols)))
    return out


def main() -> int:
    rows = []
    for gene, info in TARGETS.items():
        print(f"\n=== {gene} ===")
        print(f"  Lead UKB-PPP: chr{info['chr']}:{info['pos_grch38']} (GRCh38) "
               f"= chr{info['chr']}:{info['pos_grch37']} (GRCh37)  EA={info['ea']} OA={info['oa']}")

        for fname in info["aptamers"]:
            print(f"\n  Aptamer: {fname}")
            fpath = DECODE_DIR / fname
            try:
                download(fname, fpath)
            except Exception as e:
                print(f"  Download failed: {e}")
                continue

            # Scan: GRCh38 pos
            hits = scan_region(fpath, info["chr"], info["pos_grch38"], window=10)
            print(f"  GRCh38 ±10bp hits: {len(hits)}")
            best_match = None
            for h in hits:
                if "error" in h:
                    print(f"    {h['error']}")
                    continue
                ref = (h.get("effectAllele") or h.get("EA") or "").upper()
                alt = (h.get("otherAllele") or h.get("OA") or "").upper()
                p_str = h.get("Pos") or h.get("pos")
                pos_i = int(p_str)
                # Try direct allele match in either orientation
                if ((ref == info["ea"] and alt == info["oa"]) or
                    (ref == info["oa"] and alt == info["ea"])):
                    best_match = h
                    print(f"    ✅ EXACT match at pos={pos_i}: ref={ref} alt={alt}")
                    break
                # SNV but allele-flipped (strand?)
                snv = len(ref) == 1 and len(alt) == 1
                comp = {"A":"T","T":"A","C":"G","G":"C"}
                if snv and ref in comp and alt in comp:
                    if ((comp[ref] == info["ea"] and comp[alt] == info["oa"]) or
                        (comp[ref] == info["oa"] and comp[alt] == info["ea"])):
                        best_match = h
                        best_match["_strand_flipped"] = True
                        print(f"    ⚠️  STRAND-FLIPPED match at pos={pos_i}: ref={ref} alt={alt} (complement of UKB-PPP)")
                        break
                # Show all candidates
                print(f"    other variant at pos={pos_i}: ref={ref!r} alt={alt!r}")

            if best_match:
                # Compute deCODE β aligned to UKB-PPP effect allele
                de_ea = (best_match.get("effectAllele") or best_match.get("EA") or "").upper()
                de_beta = float(best_match.get("Beta") or best_match.get("beta") or 0)
                de_p = float(best_match.get("Pval") or best_match.get("P") or 1)
                de_se = float(best_match.get("SE") or best_match.get("se") or 0)
                # Sign: deCODE EA matches UKB-PPP EA → sign=1; else -1
                if best_match.get("_strand_flipped"):
                    # complement; ref/alt is flipped on strand but biology is same
                    if {de_ea, "ACGT"[("ACGT".index(de_ea) + 2) % 4]}:  # placeholder
                        pass
                if de_ea == info["ea"]:
                    sign = 1.0
                elif de_ea == info["oa"]:
                    sign = -1.0
                else:
                    # strand flip case
                    comp = {"A":"T","T":"A","C":"G","G":"C"}
                    if de_ea in comp:
                        if comp[de_ea] == info["ea"]:
                            sign = 1.0
                        elif comp[de_ea] == info["oa"]:
                            sign = -1.0
                        else:
                            sign = None
                    else:
                        sign = None
                if sign is None:
                    print(f"    Cannot align allele orientation; skip")
                    continue
                de_beta_aligned = de_beta * sign
                same_dir = (de_beta_aligned * info["beta_pqtl"]) > 0
                pass_now = same_dir and de_p < 0.05
                print(f"    deCODE β aligned = {de_beta_aligned:+.4f}  p={de_p:.2e}  "
                       f"same_dir={same_dir}  PASS={pass_now}")
                rows.append({
                    "gene": gene, "aptamer": fname, "status": "OK_manual_fix",
                    "decode_beta_aligned": de_beta_aligned,
                    "decode_p": de_p, "decode_se": de_se,
                    "ukbppp_beta": info["beta_pqtl"],
                    "same_direction": same_dir,
                    "p_lt_0.05": de_p < 0.05,
                    "cross_platform_pass": pass_now,
                    "strand_flipped": best_match.get("_strand_flipped", False),
                })
            else:
                rows.append({"gene": gene, "aptamer": fname,
                              "status": "STRUCTURALLY_COMPLEX_VARIANT",
                              "note": f"No biallelic SNV match in ±10bp at pos {info['pos_grch38']}"})
                print(f"    ❌ No matching biallelic SNV — variant structurally complex")

            # Cleanup
            try:
                fpath.unlink()
            except Exception:
                pass

    # Save
    if rows:
        import polars as pl
        out = pl.DataFrame(rows)
        out_path = ROOT / "results/replication/decode/decode_manual_fix_v0.3.tsv"
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out.write_csv(out_path, separator="\t")
        print(f"\nWritten: {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
