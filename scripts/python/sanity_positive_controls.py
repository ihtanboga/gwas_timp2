"""Sanity-check Wald MR for all UKB-PPP positive control proteins → Aragam 2022 CAD.

Generalized version of `sanity_pcsk9_cad.py`. For each positive control:
  1. Extract its own gene's chr from the protein .tar
  2. Filter cis ±500 kb GRCh38 + p<5e-8 + INFO>=0.8
  3. Select the lead cis-pQTL
  4. Liftover hg38→hg19
  5. Look up MarkerName in Aragam
  6. Harmonize alleles, Wald ratio + 95% CI

Write all results to a single TSV: results/mr/pilot/positive_controls_wald_table.tsv
"""
from __future__ import annotations

import math
import sys
import tarfile
import tempfile
import zipfile
from math import erfc, sqrt
from pathlib import Path

import polars as pl
from pyliftover import LiftOver

ROOT = Path("/Users/apple/Desktop/gwas")
TAR_DIR = ROOT / "data/raw/ukbppp/european"
ARAGAM_ZIP = ROOT / "data/raw/Aragam_2022_CARDIoGRAM_CAD_GWAS.zip"
ARAGAM_INNER = "CAD_GWAS_primary_discovery_meta.tsv"
OUT_TSV = ROOT / "results/mr/pilot/positive_controls_wald_table.tsv"
CIS_WINDOW = 500_000

# (gene, uniprot, OID, chr, gene_start_hg38, gene_end_hg38, expected_direction, expected_explanation)
POSITIVES = [
    ("PCSK9",   "Q8NBP7", "OID20235", "1",  55_039_447, 55_064_852, +1, "PCSK9 inhibitors reduce CV events → ↑PCSK9→↑CAD"),
    ("LPA",     "P08519", "OID30747", "6", 160_531_482, 160_664_275, +1, "↑Lp(a) → ↑CAD"),
    ("IL6R",    "P08887", "OID20385", "1", 154_405_193, 154_469_450, +1, "Tocilizumab-like IL-6R blockade is protective → ↑IL6R→↑CAD"),
    ("APOB",    "P04114", "OID30673", "2",  21_001_429,  21_044_073, +1, "↑ApoB → ↑CAD"),
    ("ANGPTL3", "Q9Y5C1", "OID20407", "1",  62_597_520,  62_606_313, +1, "ANGPTL3 LoF (evinacumab-like) is lipid+CAD protective → ↑ANGPTL3→↑CAD"),
    ("ANGPTL4", "Q9BY76", "OID20703", "19",  8_363_289,   8_374_370, -1, "ANGPTL4 LoF is CAD-protective → ↑ANGPTL4→↑CAD (direction ↑) — mixed for some; to be reviewed"),
    ("LDLR",    "P01130", "OID20240", "19", 11_089_462,  11_133_820, -1, "LDLR LoF FH→↑CAD; ↑LDLR plasma→↑LDL receptor activity→↓CAD expected → sign -"),
    ("SORT1",   "Q99523", "OID20213", "1", 109_309_568, 109_397_918, +1, "SORT1 lipid locus, ↑sortilin→↑CAD expected"),
]


def find_tar(gene: str) -> Path:
    cand = list(TAR_DIR.glob(f"{gene}_*.tar"))
    if not cand:
        raise FileNotFoundError(f"{gene} .tar not found under {TAR_DIR}")
    return cand[0]


def extract_chr_gz(tar_path: Path, gene: str, chrom: str, out_dir: Path) -> Path:
    """Extract the discovery_chr{N}_{gene}*.gz file from the tar; skip if it already exists."""
    out_dir.mkdir(parents=True, exist_ok=True)
    with tarfile.open(tar_path) as t:
        members = [m for m in t.getmembers() if f"discovery_chr{chrom}_{gene}" in m.name]
        if not members:
            raise RuntimeError(f"chr{chrom} file not present in tar: {tar_path.name}")
        m = members[0]
        target = out_dir / Path(m.name).name
        if not target.exists():
            t.extract(m, path=out_dir, set_attrs=False)
            extracted = out_dir / m.name
            extracted.rename(target)
        return target


def load_cis(gz_path: Path, chrom: str, start: int, end: int, window: int) -> pl.DataFrame:
    df = pl.read_csv(gz_path, separator=" ", schema_overrides={"CHROM": pl.Utf8})
    df = df.with_columns(
        pl.col("LOG10P").cast(pl.Float64, strict=False),
        pl.col("GENPOS").cast(pl.Int64, strict=False),
        pl.col("INFO").cast(pl.Float64, strict=False),
    )
    cis = df.filter(
        (pl.col("CHROM") == chrom)
        & (pl.col("GENPOS") >= start - window)
        & (pl.col("GENPOS") <= end + window)
        & (pl.col("LOG10P").is_not_null())
        & (pl.col("INFO") >= 0.8)
    )
    return cis


def lookup_aragam(chrom: str, pos: int, ea: str, oa: str) -> dict | None:
    keys = {
        f"{chrom}:{pos}_{ea.upper()}_{oa.upper()}",
        f"{chrom}:{pos}_{oa.upper()}_{ea.upper()}",
    }
    with zipfile.ZipFile(ARAGAM_ZIP) as z, z.open(ARAGAM_INNER) as fh:
        header = fh.readline().decode().rstrip("\n").split("\t")
        for raw in fh:
            line = raw.decode()
            mn = line.split("\t", 1)[0]
            if mn in keys:
                row = dict(zip(header, line.rstrip("\n").split("\t")))
                return row
    return None


def wald_ratio(beta_x: float, se_x: float, beta_y: float, se_y: float) -> dict:
    wald_b = beta_y / beta_x
    wald_se = abs(se_y / beta_x)
    z = wald_b / wald_se
    p = erfc(abs(z) / sqrt(2))
    or_ = math.exp(wald_b)
    or_lo = math.exp(wald_b - 1.96 * wald_se)
    or_hi = math.exp(wald_b + 1.96 * wald_se)
    return dict(wald_b=wald_b, wald_se=wald_se, z=z, p=p, OR=or_, OR_lo=or_lo, OR_hi=or_hi)


def run_one(gene: str, uniprot: str, oid: str, chrom: str, gs: int, ge: int, expected: int, note: str, lo: LiftOver) -> dict:
    out: dict = dict(gene=gene, uniprot=uniprot, oid=oid, chr=chrom)
    try:
        tar = find_tar(gene)
        gz = extract_chr_gz(tar, gene, chrom, ROOT / "data/raw/ukbppp/cis_per_chr" / tar.stem)
        cis = load_cis(gz, chrom, gs, ge, CIS_WINDOW)
        sig = cis.filter(pl.col("LOG10P") >= -math.log10(5e-8)).sort("LOG10P", descending=True)
        out["n_cis_total"] = len(cis)
        out["n_cis_sig"] = len(sig)
        if len(sig) == 0:
            out["status"] = "NO_GW_SIG_CIS"
            return out
        lead = sig.row(0, named=True)
        out["lead_pos_hg38"] = int(lead["GENPOS"])
        out["lead_id"] = lead["ID"]
        out["effect_allele"] = lead["ALLELE1"]
        out["other_allele"] = lead["ALLELE0"]
        out["eaf"] = float(lead["A1FREQ"])
        out["beta_x"] = float(lead["BETA"])
        out["se_x"] = float(lead["SE"])
        out["log10p_x"] = float(lead["LOG10P"])
        out["F_stat"] = (out["beta_x"] / out["se_x"]) ** 2
        out["N_x"] = int(lead["N"])

        res = lo.convert_coordinate(f"chr{chrom}", out["lead_pos_hg38"] - 1)
        if not res:
            out["status"] = "LIFTOVER_FAIL"
            return out
        nc, np_, _, _ = res[0]
        chr37 = nc.replace("chr", "")
        pos37 = int(np_) + 1
        out["lead_pos_hg19"] = pos37

        a = lookup_aragam(chr37, pos37, out["effect_allele"], out["other_allele"])
        if a is None:
            out["status"] = "ARAGAM_NOT_FOUND"
            return out
        out["aragam_marker"] = a["MarkerName"]
        ar_ea = a["Allele1"].upper()
        ar_oa = a["Allele2"].upper()
        if ar_ea == out["effect_allele"] and ar_oa == out["other_allele"]:
            sign = 1.0
        elif ar_ea == out["other_allele"] and ar_oa == out["effect_allele"]:
            sign = -1.0
        else:
            out["status"] = f"ALLELE_MISMATCH ukbppp=({out['effect_allele']},{out['other_allele']}) aragam=({ar_ea},{ar_oa})"
            return out
        beta_y = float(a["Effect"]) * sign
        se_y = float(a["StdErr"])
        out["beta_y"] = beta_y
        out["se_y"] = se_y
        out["p_y"] = float(a["P-value"])
        out["aragam_N"] = int(a["N"])
        out["aragam_meta"] = a["Meta_analysis"]

        w = wald_ratio(out["beta_x"], out["se_x"], beta_y, se_y)
        out.update(w)
        out["expected_direction"] = "+" if expected > 0 else "-"
        out["observed_direction"] = "+" if w["wald_b"] > 0 else "-"
        out["direction_match"] = (expected > 0 and w["wald_b"] > 0) or (expected < 0 and w["wald_b"] < 0)
        out["sanity_passed"] = out["direction_match"] and w["p"] < 0.05
        out["note"] = note
        out["status"] = "OK"
    except Exception as e:
        out["status"] = f"ERROR: {e}"
    return out


def main() -> int:
    OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
    lo = LiftOver("hg38", "hg19")
    rows = []
    for tup in POSITIVES:
        print(f"=== {tup[0]} ===", flush=True)
        r = run_one(*tup, lo=lo)
        rows.append(r)
        if r.get("status") == "OK":
            print(f"  Lead {r['lead_id']}  β_x={r['beta_x']:+.3f}  F={r['F_stat']:.0f}  β_y={r['beta_y']:+.3f}  Wald β={r['wald_b']:+.3f}  OR={r['OR']:.3f} ({r['OR_lo']:.3f}-{r['OR_hi']:.3f})  p={r['p']:.2e}  exp={r['expected_direction']} obs={r['observed_direction']}  match={r['direction_match']} p<.05={r['p']<0.05}")
        else:
            print(f"  status: {r['status']}")
    df = pl.DataFrame(rows)
    df.write_csv(OUT_TSV, separator="\t")
    print(f"\nWritten: {OUT_TSV}")
    print()
    print("=== Summary ===")
    n_ok = sum(1 for r in rows if r.get("status") == "OK")
    n_pass = sum(1 for r in rows if r.get("sanity_passed"))
    print(f"OK status: {n_ok}/{len(rows)}")
    print(f"Sanity passed (correct direction + p<0.05): {n_pass}/{n_ok}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
