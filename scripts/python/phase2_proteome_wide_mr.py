"""Phase 2A: UKB-PPP cis-pQTL → Aragam 2022 CAD proteome-wide MR (streaming).

Workflow (for each protein):
  1. Get gene coordinates from olink_protein_map_3k_v1.tsv.
  2. (skip_existing) skip if the result already exists.
  3. Download .tar from Synapse → data/raw/ukbppp/european/.
  4. Extract only the gene chr's .gz from the tar → data/raw/ukbppp/cis_per_chr/.
  5. Filter cis ±500 kb GRCh38 + INFO≥0.8 + LOG10P>=7.30 (p<5e-8).
  6. Select the lead cis-pQTL (max LOG10P).
  7. Liftover hg38→hg19.
  8. Look up marker = "{chr}:{pos}_{A1}_{A2}" in the Aragam DuckDB.
  9. Harmonize alleles, flip beta/SE if needed.
 10. Compute Wald ratio + 95% CI + p.
 11. Append the result row to the TSV.
 12. Clean the cache: delete .tar and cis_per_chr folder (disabled with --keep).

Outputs:
  - results/mr/phase2/cad_aragam2022_ukbppp_proteome_raw.tsv   (appended on the fly)
  - logs/phase2_processing_manifest.tsv                         (status per protein)

After completion:
  - Apply BH-FDR → cad_aragam2022_ukbppp_fdr.tsv
  - q<0.10 shortlist → cad_aragam2022_ukbppp_shortlist_q10.tsv
"""
from __future__ import annotations

import argparse
import csv
import math
import os
import shutil
import sys
import tarfile
import threading
import time
import warnings
from concurrent.futures import ThreadPoolExecutor, as_completed
from math import erfc, sqrt
from pathlib import Path

warnings.filterwarnings("ignore")

import duckdb
import polars as pl
import synapseclient
from pyliftover import LiftOver

# Thread-local storage for per-worker resources
_tls = threading.local()
# Append lock for TSV
_append_lock = threading.Lock()

ROOT = Path("/Users/apple/Desktop/gwas")
TAR_DIR = ROOT / "data/raw/ukbppp/european"
CHR_DIR = ROOT / "data/raw/ukbppp/cis_per_chr"
PROTEIN_MAP = ROOT / "data/raw/ukbppp/metadata/olink_protein_map_3k_v1.tsv"
ARAGAM_DB = ROOT / "data/metadata/aragam2022_lookup.duckdb"
OUT_RAW = ROOT / "results/mr/phase2/cad_aragam2022_ukbppp_proteome_raw.tsv"
MANIFEST = ROOT / "logs/phase2_processing_manifest.tsv"

CIS_WINDOW = 500_000
INFO_MIN = 0.8
LOG10P_PRIMARY = -math.log10(5e-8)  # ≈ 7.301
F_MIN = 10

OUT_COLS = [
    "gene", "uniprot", "ensembl_id", "oid", "panel",
    "chr", "gene_start_hg38", "gene_end_hg38",
    "n_cis_total", "n_cis_sig",
    "lead_id", "lead_pos_hg38", "lead_pos_hg19",
    "effect_allele", "other_allele", "eaf",
    "beta_x", "se_x", "log10p_x", "F_stat", "N_x",
    "aragam_marker", "beta_y", "se_y", "p_y", "aragam_n", "aragam_meta",
    "wald_beta", "wald_se", "wald_z", "wald_p",
    "OR", "OR_lci", "OR_uci",
    "status",
]

MANIFEST_COLS = [
    "gene", "syn_id", "size_mb", "elapsed_s", "status",
    "n_cis_total", "n_cis_sig", "wald_p", "OR", "ts",
]


def get_synapse_id_for_gene(syn: synapseclient.Synapse, gene: str) -> str | None:
    """ID of the gene_*.tar file in the syn51365303 European discovery folder."""
    children = list(syn.getChildren("syn51365303", includeTypes=["file"]))
    for c in children:
        if c["name"].split("_", 1)[0] == gene:
            return c["id"]
    return None


def load_panel(map_path: Path) -> pl.DataFrame:
    df = pl.read_csv(map_path, separator="\t")
    # Columns to use:
    cols = ["UKBPPP_ProteinID", "OlinkID", "UniProt", "Panel",
            "HGNC.symbol", "ensembl_id", "chr", "gene_start", "gene_end"]
    df = df.select(cols).rename({"HGNC.symbol": "gene"})
    df = df.filter(pl.col("gene").is_not_null() & (pl.col("gene") != "") & pl.col("chr").is_not_null())
    # autosome only
    df = df.with_columns(pl.col("chr").cast(pl.Utf8))
    df = df.filter(pl.col("chr").is_in([str(i) for i in range(1, 23)]))
    return df


def download_tar(syn: synapseclient.Synapse, syn_id: str, gene: str) -> Path:
    """Skip if the tar already exists, otherwise download from Synapse."""
    existing = list(TAR_DIR.glob(f"{gene}_*.tar"))
    if existing:
        return existing[0]
    e = syn.get(syn_id, downloadLocation=str(TAR_DIR))
    return Path(e.path)


def extract_chr_gz(tar_path: Path, gene: str, chrom: str) -> Path:
    out_dir = CHR_DIR / tar_path.stem
    out_dir.mkdir(parents=True, exist_ok=True)
    target_pattern = f"discovery_chr{chrom}_{gene}"
    target_path = None
    with tarfile.open(tar_path) as t:
        for m in t.getmembers():
            if target_pattern in m.name and m.name.endswith(".gz"):
                t.extract(m, path=out_dir, set_attrs=False)
                target_path = out_dir / m.name
                break
    if target_path is None:
        raise RuntimeError(f"chr{chrom} file not found in tar: {tar_path.name}")
    return target_path


def load_cis(gz_path: Path, chrom: str, gene_start: int, gene_end: int) -> pl.DataFrame:
    df = pl.read_csv(gz_path, separator=" ", schema_overrides={"CHROM": pl.Utf8})
    df = df.with_columns(
        pl.col("LOG10P").cast(pl.Float64, strict=False),
        pl.col("GENPOS").cast(pl.Int64, strict=False),
        pl.col("INFO").cast(pl.Float64, strict=False),
    )
    cis = df.filter(
        (pl.col("CHROM") == chrom)
        & (pl.col("GENPOS") >= gene_start - CIS_WINDOW)
        & (pl.col("GENPOS") <= gene_end + CIS_WINDOW)
        & (pl.col("LOG10P").is_not_null())
        & (pl.col("INFO") >= INFO_MIN)
    )
    return cis


def aragam_lookup(con: duckdb.DuckDBPyConnection, chrom_int: int, pos: int, ea: str, oa: str) -> dict | None:
    keys = (f"{chrom_int}:{pos}_{ea.upper()}_{oa.upper()}", f"{chrom_int}:{pos}_{oa.upper()}_{ea.upper()}")
    res = con.execute("SELECT * FROM aragam WHERE marker = ? OR marker = ? LIMIT 1", list(keys)).fetchone()
    if not res:
        return None
    cols = [d[0] for d in con.description]
    return dict(zip(cols, res))


def wald(beta_x, se_x, beta_y, se_y) -> dict:
    wb = beta_y / beta_x
    wse = abs(se_y / beta_x)
    z = wb / wse
    p = erfc(abs(z) / sqrt(2))
    return dict(
        wald_beta=wb, wald_se=wse, wald_z=z, wald_p=p,
        OR=math.exp(wb), OR_lci=math.exp(wb - 1.96 * wse), OR_uci=math.exp(wb + 1.96 * wse),
    )


def append_row(path: Path, cols: list[str], row: dict) -> None:
    """Thread-safe TSV append."""
    with _append_lock:
        new = not path.exists()
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("a", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
            if new:
                w.writeheader()
            w.writerow({k: row.get(k, "") for k in cols})


def _get_worker_resources(token: str, db_path: Path):
    """Lazy per-thread Synapse, DuckDB connection (cursor), LiftOver."""
    if not hasattr(_tls, "syn"):
        s = synapseclient.Synapse()
        s.login(authToken=token, silent=True)
        _tls.syn = s
        _tls.con = duckdb.connect(str(db_path), read_only=True)
        _tls.lo = LiftOver("hg38", "hg19")
    return _tls.syn, _tls.con, _tls.lo


def _build_syn_id_cache(syn: synapseclient.Synapse) -> dict[str, str]:
    """Convert all European discovery file names into a gene → syn_id mapping."""
    children = list(syn.getChildren("syn51365303", includeTypes=["file"]))
    return {c["name"].split("_", 1)[0]: c["id"] for c in children}


def already_done(path: Path, gene: str) -> bool:
    if not path.exists():
        return False
    with path.open() as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for r in reader:
            if r.get("gene") == gene:
                return True
    return False


def process_gene(
    syn: synapseclient.Synapse,
    con: duckdb.DuckDBPyConnection,
    lo: LiftOver,
    panel_row: dict,
    keep_files: bool,
    syn_id_cache: dict[str, str] | None = None,
) -> dict:
    gene = panel_row["gene"]
    chrom = str(panel_row["chr"])
    out: dict = {
        "gene": gene,
        "uniprot": panel_row.get("UniProt", ""),
        "ensembl_id": panel_row.get("ensembl_id", ""),
        "oid": panel_row.get("OlinkID", ""),
        "panel": panel_row.get("Panel", ""),
        "chr": chrom,
        "gene_start_hg38": panel_row.get("gene_start", ""),
        "gene_end_hg38": panel_row.get("gene_end", ""),
    }
    t0 = time.time()
    try:
        if syn_id_cache is not None:
            syn_id = syn_id_cache.get(gene)
        else:
            syn_id = get_synapse_id_for_gene(syn, gene)
        if syn_id is None:
            out["status"] = "NO_SYN_ID"
            return out
        tar_path = download_tar(syn, syn_id, gene)
        size_mb = tar_path.stat().st_size / 1e6

        gz = extract_chr_gz(tar_path, gene, chrom)
        gs, ge = int(panel_row["gene_start"]), int(panel_row["gene_end"])
        cis = load_cis(gz, chrom, gs, ge)
        out["n_cis_total"] = len(cis)
        sig = cis.filter(pl.col("LOG10P") >= LOG10P_PRIMARY).sort("LOG10P", descending=True)
        out["n_cis_sig"] = len(sig)
        if len(sig) == 0:
            out["status"] = "NO_GW_SIG_CIS"
            return out
        lead = sig.row(0, named=True)
        out["lead_id"] = lead["ID"]
        out["lead_pos_hg38"] = int(lead["GENPOS"])
        out["effect_allele"] = lead["ALLELE1"]
        out["other_allele"] = lead["ALLELE0"]
        out["eaf"] = float(lead["A1FREQ"])
        out["beta_x"] = float(lead["BETA"])
        out["se_x"] = float(lead["SE"])
        out["log10p_x"] = float(lead["LOG10P"])
        out["F_stat"] = (out["beta_x"] / out["se_x"]) ** 2
        out["N_x"] = int(lead["N"])
        if out["F_stat"] < F_MIN:
            out["status"] = f"WEAK_F<{F_MIN}"
            return out

        res = lo.convert_coordinate(f"chr{chrom}", out["lead_pos_hg38"] - 1)
        if not res:
            out["status"] = "LIFTOVER_FAIL"
            return out
        nc, np_, _, _ = res[0]
        chrom_int = int(nc.replace("chr", ""))
        pos37 = int(np_) + 1
        out["lead_pos_hg19"] = pos37

        a = aragam_lookup(con, chrom_int, pos37, out["effect_allele"], out["other_allele"])
        if a is None:
            out["status"] = "ARAGAM_NOT_FOUND"
            return out
        out["aragam_marker"] = a["marker"]
        ar_ea, ar_oa = a["effect_allele"], a["other_allele"]
        if ar_ea == out["effect_allele"] and ar_oa == out["other_allele"]:
            sign = 1.0
        elif ar_ea == out["other_allele"] and ar_oa == out["effect_allele"]:
            sign = -1.0
        else:
            out["status"] = f"ALLELE_MISMATCH ukbppp=({out['effect_allele']},{out['other_allele']}) aragam=({ar_ea},{ar_oa})"
            return out
        beta_y = float(a["beta"]) * sign
        se_y = float(a["se"])
        out["beta_y"] = beta_y
        out["se_y"] = se_y
        out["p_y"] = float(a["p"])
        out["aragam_n"] = int(a["n_total"])
        out["aragam_meta"] = a["meta_subset"]
        out.update(wald(out["beta_x"], out["se_x"], beta_y, se_y))
        out["status"] = "OK"
    except Exception as e:
        out["status"] = f"ERROR: {e}"
    finally:
        elapsed = time.time() - t0
        out["_elapsed_s"] = elapsed
        # Cache cleanup
        if not keep_files:
            try:
                tar_path = next(TAR_DIR.glob(f"{gene}_*.tar"), None)
                if tar_path is not None:
                    tar_path.unlink()
                cis_subdir = next(CHR_DIR.glob(f"{gene}_*"), None)
                if cis_subdir is not None and cis_subdir.is_dir():
                    shutil.rmtree(cis_subdir)
            except Exception:
                pass
    return out


def _worker(token: str, db_path: Path, panel_row: dict, syn_id_cache: dict[str, str], keep_files: bool) -> dict:
    syn, con, lo = _get_worker_resources(token, db_path)
    return process_gene(syn, con, lo, panel_row, keep_files=keep_files, syn_id_cache=syn_id_cache)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--genes", nargs="+", help="run only these genes (for testing/pilot)")
    ap.add_argument("--limit", type=int, default=None, help="first N proteins")
    ap.add_argument("--skip-existing", action="store_true", help="skip if gene already in OUT_RAW")
    ap.add_argument("--keep", action="store_true", help="do not delete downloaded .tar and cis_per_chr files")
    ap.add_argument("--out", default=str(OUT_RAW), help="output TSV path")
    ap.add_argument("--workers", type=int, default=1, help="number of parallel workers (default 1, recommended 4-8)")
    args = ap.parse_args()

    out_path = Path(args.out)
    token = os.environ.get("SYNAPSE_AUTH_TOKEN")
    if not token:
        print("ERROR: SYNAPSE_AUTH_TOKEN not set", file=sys.stderr)
        return 1

    # Main thread Synapse (for syn_id cache)
    syn_main = synapseclient.Synapse()
    syn_main.login(authToken=token, silent=True)

    panel = load_panel(PROTEIN_MAP)
    if args.genes:
        panel = panel.filter(pl.col("gene").is_in(args.genes))
    if args.limit:
        panel = panel.head(args.limit)

    print(f"Number of proteins to run: {len(panel)}")
    print(f"Output: {out_path}")
    print(f"Cache cleanup: {'OFF' if args.keep else 'ON'}")
    print(f"Workers: {args.workers}", flush=True)

    print("Preparing Synapse syn_id cache...", flush=True)
    syn_id_cache = _build_syn_id_cache(syn_main)
    print(f"  {len(syn_id_cache)} files cached.\n", flush=True)

    rows = list(panel.iter_rows(named=True))
    if args.skip_existing:
        rows = [r for r in rows if not already_done(out_path, r["gene"])]
        print(f"  skip-existing → {len(rows)} remaining", flush=True)
    n = len(rows)

    if args.workers <= 1:
        for i, row in enumerate(rows, 1):
            gene = row["gene"]
            r = _worker(token, ARAGAM_DB, row, syn_id_cache, args.keep)
            append_row(out_path, OUT_COLS, r)
            manifest_row = {
                "gene": gene, "syn_id": syn_id_cache.get(gene, ""), "size_mb": "",
                "elapsed_s": f"{r.get('_elapsed_s', 0):.1f}",
                "status": r.get("status", ""),
                "n_cis_total": r.get("n_cis_total", ""), "n_cis_sig": r.get("n_cis_sig", ""),
                "wald_p": r.get("wald_p", ""), "OR": r.get("OR", ""),
                "ts": time.strftime("%Y-%m-%d %H:%M:%S"),
            }
            append_row(MANIFEST, MANIFEST_COLS, manifest_row)
            if r.get("status") == "OK":
                print(f"[{i:4d}/{n}] {gene:14s} OK  p={r['wald_p']:.2e} OR={r['OR']:.3f} ({r['_elapsed_s']:.0f}s)", flush=True)
            else:
                print(f"[{i:4d}/{n}] {gene:14s} {r.get('status','')} ({r.get('_elapsed_s',0):.0f}s)", flush=True)
    else:
        completed = 0
        with ThreadPoolExecutor(max_workers=args.workers) as exe:
            futures = {exe.submit(_worker, token, ARAGAM_DB, row, syn_id_cache, args.keep): row["gene"] for row in rows}
            for fut in as_completed(futures):
                gene = futures[fut]
                completed += 1
                try:
                    r = fut.result()
                except Exception as e:
                    r = {"gene": gene, "status": f"WORKER_EXCEPTION: {e}", "_elapsed_s": 0}
                append_row(out_path, OUT_COLS, r)
                manifest_row = {
                    "gene": gene, "syn_id": syn_id_cache.get(gene, ""), "size_mb": "",
                    "elapsed_s": f"{r.get('_elapsed_s', 0):.1f}",
                    "status": r.get("status", ""),
                    "n_cis_total": r.get("n_cis_total", ""), "n_cis_sig": r.get("n_cis_sig", ""),
                    "wald_p": r.get("wald_p", ""), "OR": r.get("OR", ""),
                    "ts": time.strftime("%Y-%m-%d %H:%M:%S"),
                }
                append_row(MANIFEST, MANIFEST_COLS, manifest_row)
                if r.get("status") == "OK":
                    print(f"[{completed:4d}/{n}] {gene:14s} OK  p={r['wald_p']:.2e} OR={r['OR']:.3f} ({r['_elapsed_s']:.0f}s)", flush=True)
                else:
                    print(f"[{completed:4d}/{n}] {gene:14s} {r.get('status','')} ({r.get('_elapsed_s',0):.0f}s)", flush=True)

    print(f"\nDone. Results: {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
