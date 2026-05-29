"""Sanity-check single-locus MR: PCSK9 cis-pQTL → Aragam 2022 CAD.

Expected direction: genetically higher plasma PCSK9 → higher CAD risk
(known: PCSK9 inhibition reduces cardiovascular events).

Steps:
1. Read PCSK9 chr1 sumstats (GRCh38).
2. Filter to the gene body ±500 kb cis window.
3. Pull p < 5e-8 SNPs, select the strongest as the "lead cis-pQTL".
4. Liftover GRCh38 → GRCh37.
5. Look up in Aragam by chr:bp_A1_A2 (try both orientations; flip beta if swapped).
6. Wald ratio: beta_CAD / beta_pQTL, with the SE ratio formula, then OR + 95% CI.
"""
from __future__ import annotations

import gzip
import math
import sys
from pathlib import Path

import polars as pl
from pyliftover import LiftOver

# Constants
ROOT = Path("/Users/apple/Desktop/gwas")
PCSK9_FILE = (
    ROOT
    / "data/raw/ukbppp/cis_per_chr/PCSK9_Q8NBP7_OID20235_v1_Cardiometabolic"
    / "discovery_chr1_PCSK9:Q8NBP7:OID20235:v1:Cardiometabolic.gz"
)
ARAGAM_ZIP = ROOT / "data/raw/Aragam_2022_CARDIoGRAM_CAD_GWAS.zip"
ARAGAM_INNER = "CAD_GWAS_primary_discovery_meta.tsv"

# PCSK9 GRCh38 coordinates (from the UKB-PPP protein map)
PCSK9_CHR = "1"
PCSK9_START_38 = 55_039_447
PCSK9_END_38 = 55_064_852
CIS_WINDOW = 500_000


def load_pcsk9_cis() -> pl.DataFrame:
    print(f"Reading PCSK9 sumstats: {PCSK9_FILE.name}", flush=True)
    df = pl.read_csv(PCSK9_FILE, separator=" ", schema_overrides={"CHROM": pl.Utf8})
    print(f"  total SNPs: {len(df):,}")
    df = df.with_columns(
        pl.col("LOG10P").cast(pl.Float64, strict=False).alias("LOG10P"),
        pl.col("GENPOS").cast(pl.Int64, strict=False),
    )
    cis = df.filter(
        (pl.col("CHROM") == PCSK9_CHR)
        & (pl.col("GENPOS") >= PCSK9_START_38 - CIS_WINDOW)
        & (pl.col("GENPOS") <= PCSK9_END_38 + CIS_WINDOW)
        & (pl.col("LOG10P").is_not_null())
        & (pl.col("INFO") >= 0.8)
    )
    print(f"  cis window ±500 kb GRCh38: {len(cis):,}")
    sig = cis.filter(pl.col("LOG10P") >= -math.log10(5e-8))
    print(f"  p<5e-8 (LOG10P>=7.30): {len(sig):,}")
    return sig.sort("LOG10P", descending=True)


def liftover_38_to_37(chrom: str, pos: int, lo: LiftOver) -> tuple[str, int] | None:
    res = lo.convert_coordinate(f"chr{chrom}", pos - 1)
    if not res:
        return None
    nc, np_, _, _ = res[0]
    return nc.replace("chr", ""), int(np_) + 1


def lookup_aragam(chrom: str, pos: int, ea: str, oa: str) -> pl.DataFrame | None:
    # Aragam MarkerName: chr:bp_A_B (UPPERCASE in MarkerName)
    # Allele1 column (lowercase) = effect allele
    keys = [
        f"{chrom}:{pos}_{ea.upper()}_{oa.upper()}",
        f"{chrom}:{pos}_{oa.upper()}_{ea.upper()}",
    ]
    print(f"  Searching in Aragam: {keys}", flush=True)
    # Stream the zip; pull only matching lines
    import zipfile

    found = []
    with zipfile.ZipFile(ARAGAM_ZIP) as z, z.open(ARAGAM_INNER) as fh:
        header = fh.readline().decode().rstrip("\n").split("\t")
        for raw in fh:
            line = raw.decode()
            mn = line.split("\t", 1)[0]
            if mn in keys:
                found.append(dict(zip(header, line.rstrip("\n").split("\t"))))
                if len(found) >= 2:
                    break
    if not found:
        return None
    return pl.DataFrame(found)


def main() -> int:
    cis = load_pcsk9_cis()
    if len(cis) == 0:
        print("ERROR: no genome-wide significant SNP found in the cis region.")
        return 1
    lead = cis.row(0, named=True)
    print()
    print("=== Lead cis-pQTL (UKB-PPP, GRCh38) ===")
    for k in ("CHROM", "GENPOS", "ID", "ALLELE0", "ALLELE1", "A1FREQ", "BETA", "SE", "LOG10P", "N"):
        print(f"  {k}: {lead[k]}")

    lo = LiftOver("hg38", "hg19")
    lifted = liftover_38_to_37(str(lead["CHROM"]), int(lead["GENPOS"]), lo)
    if lifted is None:
        print("ERROR: liftover failed.")
        return 1
    chr37, pos37 = lifted
    print(f"\n=== Liftover GRCh37 ===  chr{chr37}:{pos37}")

    # ALLELE1 = effect allele in UKB-PPP (per regenie convention)
    ea_38 = str(lead["ALLELE1"])
    oa_38 = str(lead["ALLELE0"])
    aragam = lookup_aragam(chr37, pos37, ea_38, oa_38)
    if aragam is None or len(aragam) == 0:
        print("ERROR: this variant was not found in Aragam.")
        return 1

    a = aragam.row(0, named=True)
    print("\n=== Aragam match ===")
    for k in ("MarkerName", "CHR", "BP", "Allele1", "Allele2", "Freq1", "Effect", "StdErr", "P-value", "Cases", "N"):
        print(f"  {k}: {a[k]}")

    # Allele harmonization
    ar_ea = a["Allele1"].upper()
    ar_oa = a["Allele2"].upper()
    flip = False
    if ar_ea == ea_38 and ar_oa == oa_38:
        sign = 1.0
        print("  alleles match: no flip")
    elif ar_ea == oa_38 and ar_oa == ea_38:
        sign = -1.0
        flip = True
        print("  alleles SWAPPED in Aragam: flipping beta")
    else:
        print(f"  ERROR: alleles mismatch UKB-PPP=({ea_38},{oa_38}) Aragam=({ar_ea},{ar_oa})")
        return 1

    beta_x = float(lead["BETA"])
    se_x = float(lead["SE"])
    log10p_x = float(lead["LOG10P"])
    p_x = 10 ** (-log10p_x)
    F = (beta_x / se_x) ** 2

    beta_y = float(a["Effect"]) * sign
    se_y = float(a["StdErr"])
    p_y = float(a["P-value"])

    # Wald ratio
    wald_beta = beta_y / beta_x
    wald_se = abs(se_y / beta_x)  # delta-method approximation ignoring se_x
    or_ = math.exp(wald_beta)
    or_lo = math.exp(wald_beta - 1.96 * wald_se)
    or_hi = math.exp(wald_beta + 1.96 * wald_se)
    z = wald_beta / wald_se
    # two-sided p
    from math import erfc, sqrt
    p_wald = erfc(abs(z) / sqrt(2))

    print("\n=== Wald Ratio MR (PCSK9 cis-pQTL → CAD) ===")
    print(f"  Exposure (UKB-PPP PCSK9):  beta={beta_x:+.4f}  se={se_x:.4f}  p={p_x:.2e}  F={F:.0f}")
    print(f"  Outcome  (Aragam CAD):     beta={beta_y:+.4f}  se={se_y:.4f}  p={p_y:.2e}")
    print()
    print(f"  Wald beta  : {wald_beta:+.4f}")
    print(f"  Wald se    : {wald_se:.4f}")
    print(f"  Wald z     : {z:+.2f}")
    print(f"  Wald p     : {p_wald:.2e}")
    print(f"  OR per 1 SD: {or_:.3f}  (95% CI {or_lo:.3f} – {or_hi:.3f})")
    print()
    direction = "↑ PCSK9 → ↑ CAD" if wald_beta > 0 else "↑ PCSK9 → ↓ CAD"
    print(f"  Direction: {direction}")
    print("  Expected: ↑ PCSK9 → ↑ CAD (PCSK9 inhibitors reduce CV events)")
    if wald_beta > 0 and p_wald < 0.05:
        print("  ✅ SANITY CHECK PASSED")
    else:
        print("  ⚠️  Unexpected direction / non-significance — to be reviewed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
