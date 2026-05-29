"""Phase 3: prepare coloc inputs for the q<0.10 frozen shortlist.

For each target:
  1. Lead cis-pQTL position (GRCh37 and GRCh38).
  2. ±1 Mb window.
  3. Range-fetch the UKB-PPP cis chromosome file (filter the region from the full chr).
  4. Pull all SNPs of the same GRCh37 region from the Aragam DuckDB.
  5. Match SNPs via liftover.
  6. Write coloc input parquet: SNP, chr, pos_grch37, ea, oa, MAF, N, beta, varbeta, type, s.
  7. For coloc.abf the two datasets go into one combined file.

Output: data/loci/<gene>__cad.parquet (single file, with two dataset_id values)
"""
from __future__ import annotations

import argparse
import csv
import gzip
import io
import math
import os
import sys
import threading
import time
import warnings
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

warnings.filterwarnings("ignore")

import duckdb
import polars as pl
import requests
import synapseclient
from pyliftover import LiftOver

ROOT = Path("/Users/apple/Desktop/gwas")
SHORTLIST = ROOT / "results/mr/phase2/cad_aragam2022_ukbppp_shortlist_q10_gene_FROZEN.tsv"
ARAGAM_DB = ROOT / "data/metadata/aragam2022_lookup.duckdb"
OUT_DIR = ROOT / "data/loci"
LOG_FILE = ROOT / "logs/phase3_coloc_inputs.log"
PROTEIN_MAP = ROOT / "data/raw/ukbppp/metadata/olink_protein_map_3k_v1.tsv"

LOCUS_WINDOW = 1_000_000  # ±1 Mb (analysis_params coloc.locus_window_kb=1000)
INFO_MIN = 0.5            # relaxed for coloc (all SNPs in the region)

_tls = threading.local()
_lock = threading.Lock()


def _parse_tar_header(h: bytes) -> dict | None:
    if len(h) < 512 or h[:1] == b"\x00":
        return None
    name = h[:100].rstrip(b"\x00").decode("utf-8", errors="replace")
    if not name:
        return None
    size_str = h[124:136].rstrip(b"\x00 ").decode()
    try:
        size = int(size_str, 8) if size_str else 0
    except ValueError:
        return None
    return {"name": name, "size": size}


def find_member(session, url: str, name_token: str, max_members: int = 60) -> dict | None:
    offset = 0
    for _ in range(max_members):
        end = offset + 4095
        r = session.get(url, headers={"Range": f"bytes={offset}-{end}"}, timeout=60)
        if r.status_code not in (200, 206):
            return None
        h = _parse_tar_header(r.content[:512])
        if h is None:
            return None
        if name_token in h["name"]:
            return {"name": h["name"], "content_offset": offset + 512, "size": h["size"]}
        padded = (h["size"] + 511) // 512 * 512
        offset += 512 + padded
    return None


def fetch_range(session, url: str, start: int, length: int) -> bytes:
    end = start + length - 1
    r = session.get(url, headers={"Range": f"bytes={start}-{end}"}, timeout=300, stream=True)
    if r.status_code not in (200, 206):
        raise RuntimeError(f"Range fetch HTTP {r.status_code}")
    return b"".join(c for c in r.iter_content(1 << 20) if c)


def get_presigned_url(syn, syn_id: str) -> str:
    fh = syn.restGET(f"/entity/{syn_id}/filehandles")["list"][0]
    resp = syn._getFileHandleDownload(fileHandleId=fh["id"], objectId=syn_id, objectType="FileEntity")
    return resp["preSignedURL"]


def _resources(token: str, db_path: Path):
    if not hasattr(_tls, "syn"):
        s = synapseclient.Synapse()
        s.login(authToken=token, silent=True)
        _tls.syn = s
        _tls.con = duckdb.connect(str(db_path), read_only=True)
        _tls.lo38_19 = LiftOver("hg38", "hg19")
        _tls.lo19_38 = LiftOver("hg19", "hg38")
        _tls.session = requests.Session()
        _tls.session.headers.update({"Connection": "keep-alive"})
    return _tls.syn, _tls.con, _tls.lo38_19, _tls.lo19_38, _tls.session


def build_syn_id_cache(syn) -> dict[str, str]:
    children = list(syn.getChildren("syn51365303", includeTypes=["file"]))
    return {c["name"].split("_", 1)[0]: c["id"] for c in children}


def aragam_region(con, chrom: int, start_grch37: int, end_grch37: int) -> pl.DataFrame:
    rows = con.execute(
        """SELECT marker, chr, pos_grch37, effect_allele, other_allele, eaf, beta, se, p, n_case, n_total, meta_subset
           FROM aragam WHERE chr = ? AND pos_grch37 BETWEEN ? AND ?""",
        [chrom, start_grch37, end_grch37],
    ).fetchall()
    schema = {
        "marker": pl.Utf8, "chr": pl.Int64, "pos_grch37": pl.Int64,
        "effect_allele": pl.Utf8, "other_allele": pl.Utf8,
        "eaf": pl.Float64, "beta": pl.Float64, "se": pl.Float64, "p": pl.Float64,
        "n_case": pl.Int64, "n_total": pl.Int64, "meta_subset": pl.Utf8,
    }
    return pl.DataFrame(rows, schema=schema, orient="row")


def load_panel(map_path: Path) -> pl.DataFrame:
    df = pl.read_csv(map_path, separator="\t")
    cols = ["UKBPPP_ProteinID","OlinkID","UniProt","Panel","HGNC.symbol","ensembl_id","chr","gene_start","gene_end"]
    df = df.select(cols).rename({"HGNC.symbol":"gene"})
    df = df.filter(pl.col("gene").is_not_null() & (pl.col("gene") != "") & pl.col("chr").is_not_null())
    return df.with_columns(pl.col("chr").cast(pl.Utf8))


def process_target(token: str, db_path: Path, target_row: dict, panel_lookup: dict, syn_id_cache: dict) -> dict:
    gene = target_row["gene"]
    chrom = str(target_row["chr"])
    lead_pos_38 = int(target_row["lead_pos_hg38"])
    lead_pos_19 = int(target_row["lead_pos_hg19"])
    out: dict = dict(gene=gene, status="", n_pqtl_snps=0, n_aragam_snps=0, n_intersect=0)
    t0 = time.time()
    try:
        syn, con, lo38_19, lo19_38, sess = _resources(token, db_path)
        syn_id = syn_id_cache.get(gene)
        if syn_id is None:
            out["status"] = "NO_SYN_ID"
            out["_elapsed_s"] = time.time() - t0; return out

        # 1) Download the whole chr from the UKB-PPP cis chromosome (the full chr region for the ±1 Mb window is 16-40 MB for a small protein)
        url = get_presigned_url(syn, syn_id)
        member = find_member(sess, url, f"discovery_chr{chrom}_{gene}")
        if member is None:
            url = get_presigned_url(syn, syn_id)
            member = find_member(sess, url, f"discovery_chr{chrom}_{gene}")
            if member is None:
                out["status"] = "TAR_MEMBER_NOT_FOUND"
                out["_elapsed_s"] = time.time() - t0; return out
        gz_bytes = fetch_range(sess, url, member["content_offset"], member["size"])
        with gzip.GzipFile(fileobj=io.BytesIO(gz_bytes)) as gz:
            df = pl.read_csv(gz.read(), separator=" ", schema_overrides={"CHROM": pl.Utf8})
        df = df.with_columns(
            pl.col("LOG10P").cast(pl.Float64, strict=False),
            pl.col("GENPOS").cast(pl.Int64, strict=False),
            pl.col("INFO").cast(pl.Float64, strict=False),
            pl.col("BETA").cast(pl.Float64, strict=False),
            pl.col("SE").cast(pl.Float64, strict=False),
            pl.col("A1FREQ").cast(pl.Float64, strict=False),
            pl.col("N").cast(pl.Int64, strict=False),
        )
        # ±1 Mb GRCh38 window (UKB-PPP build = GRCh38)
        pqtl = df.filter(
            (pl.col("CHROM") == chrom)
            & (pl.col("GENPOS") >= lead_pos_38 - LOCUS_WINDOW)
            & (pl.col("GENPOS") <= lead_pos_38 + LOCUS_WINDOW)
            & (pl.col("INFO") >= INFO_MIN)
            & (pl.col("LOG10P").is_not_null())
        ).select(["ID","CHROM","GENPOS","ALLELE0","ALLELE1","A1FREQ","BETA","SE","LOG10P","N","INFO"])
        pqtl = pqtl.rename({
            "ID":"snp_pqtl","CHROM":"chr","GENPOS":"pos_grch38",
            "ALLELE0":"oa_pqtl","ALLELE1":"ea_pqtl","A1FREQ":"eaf_pqtl",
            "BETA":"beta_pqtl","SE":"se_pqtl","LOG10P":"log10p_pqtl","N":"n_pqtl","INFO":"info_pqtl"
        })
        # GRCh37 position of the SNPs (for matching with Aragam)
        # ID format "1:55505647:G:T:imp:v1" — content GRCh37, GENPOS GRCh38. Take GRCh37 pos from the ID.
        pqtl = pqtl.with_columns(
            pl.col("snp_pqtl").str.split(":").list.get(1).cast(pl.Int64).alias("pos_grch37"),
        )
        out["n_pqtl_snps"] = len(pqtl)

        # 2) Aragam region (GRCh37, ±1 Mb)
        ar = aragam_region(con, int(chrom), lead_pos_19 - LOCUS_WINDOW, lead_pos_19 + LOCUS_WINDOW)
        ar = ar.rename({
            "marker":"snp_aragam","effect_allele":"ea_aragam","other_allele":"oa_aragam",
            "eaf":"eaf_aragam","beta":"beta_aragam","se":"se_aragam","p":"p_aragam",
            "n_case":"n_case_aragam","n_total":"n_total_aragam","meta_subset":"meta_aragam",
        })
        out["n_aragam_snps"] = len(ar)

        # 3) Merge: chr+pos_grch37+ea/oa match
        # Aragam alleles already UPPERCASE in DB; pqtl ea/oa from ALLELE1/ALLELE0 also UPPER.
        # Two-way join: same orientation OR swapped orientation
        same = pqtl.join(ar, left_on=["pos_grch37","ea_pqtl","oa_pqtl"],
                              right_on=["pos_grch37","ea_aragam","oa_aragam"],
                              how="inner").with_columns(pl.lit(1.0).alias("flip"))
        swap = pqtl.join(ar, left_on=["pos_grch37","ea_pqtl","oa_pqtl"],
                              right_on=["pos_grch37","oa_aragam","ea_aragam"],
                              how="inner").with_columns(pl.lit(-1.0).alias("flip"))
        # in swap, flip beta_aragam
        swap = swap.with_columns((pl.col("beta_aragam") * pl.col("flip")).alias("beta_aragam"),
                                  (1.0 - pl.col("eaf_aragam")).alias("eaf_aragam"))
        # Bring Aragam alleles to the same orientation as pQTL (for same-orientation reporting)
        merged = pl.concat([same, swap], how="diagonal_relaxed")
        # There may be duplicates for the same pos_grch37 (pQTL multiallelic) — keep first
        merged = merged.unique(subset=["pos_grch37","ea_pqtl","oa_pqtl"], keep="first")
        out["n_intersect"] = len(merged)

        if len(merged) < 100:
            out["status"] = f"FEW_INTERSECT_n={len(merged)}"
            out["_elapsed_s"] = time.time() - t0; return out

        # 4) Write coloc input parquet
        # MAF: pQTL eaf; varbeta = se^2; type:
        #   pqtl: quant
        #   aragam: cc, s = ncase / ntotal
        merged = merged.with_columns(
            pl.col("beta_pqtl").pow(2).alias("varbeta_pqtl_sq"),  # placeholder
        )
        merged = merged.with_columns([
            (pl.col("se_pqtl") ** 2).alias("varbeta_pqtl"),
            (pl.col("se_aragam") ** 2).alias("varbeta_aragam"),
            pl.when(pl.col("eaf_pqtl") > 0.5).then(1 - pl.col("eaf_pqtl")).otherwise(pl.col("eaf_pqtl")).alias("maf_pqtl"),
            pl.when(pl.col("eaf_aragam") > 0.5).then(1 - pl.col("eaf_aragam")).otherwise(pl.col("eaf_aragam")).alias("maf_aragam"),
            (pl.col("n_case_aragam") / pl.col("n_total_aragam")).alias("s_aragam"),
        ])

        out_path = OUT_DIR / f"{gene}__cad_locus.parquet"
        OUT_DIR.mkdir(parents=True, exist_ok=True)
        merged.write_parquet(out_path)
        out["out_path"] = str(out_path.relative_to(ROOT))
        out["status"] = "OK"
    except Exception as e:
        out["status"] = f"ERROR: {type(e).__name__}: {str(e)[:200]}"
    out["_elapsed_s"] = time.time() - t0
    return out


def append_log(row: dict, cols: list[str]) -> None:
    with _lock:
        new = not LOG_FILE.exists()
        LOG_FILE.parent.mkdir(parents=True, exist_ok=True)
        with LOG_FILE.open("a", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
            if new:
                w.writeheader()
            w.writerow({k: row.get(k, "") for k in cols})


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--genes", nargs="+")
    args = ap.parse_args()

    token = os.environ.get("SYNAPSE_AUTH_TOKEN")
    if not token:
        print("ERROR: SYNAPSE_AUTH_TOKEN not set"); return 1

    syn_main = synapseclient.Synapse()
    syn_main.login(authToken=token, silent=True)
    syn_id_cache = build_syn_id_cache(syn_main)

    panel = load_panel(PROTEIN_MAP)
    panel_lookup = {r["gene"]: r for r in panel.iter_rows(named=True)}

    sl = pl.read_csv(SHORTLIST, separator="\t")
    if args.genes:
        sl = sl.filter(pl.col("gene").is_in(args.genes))
    if args.limit:
        sl = sl.head(args.limit)
    print(f"Shortlist target count: {len(sl)}")
    print(f"Workers: {args.workers}\n", flush=True)

    cols = ["gene","status","n_pqtl_snps","n_aragam_snps","n_intersect","out_path","_elapsed_s"]
    rows = list(sl.iter_rows(named=True))
    n = len(rows)
    completed = 0
    t_start = time.time()
    with ThreadPoolExecutor(max_workers=args.workers) as exe:
        futures = {exe.submit(process_target, token, ARAGAM_DB, r, panel_lookup, syn_id_cache): r["gene"] for r in rows}
        for fut in as_completed(futures):
            gene = futures[fut]
            completed += 1
            try:
                r = fut.result()
            except Exception as e:
                r = {"gene": gene, "status": f"WORKER_EXCEPTION: {e}", "_elapsed_s": 0}
            append_log(r, cols)
            avg = (time.time() - t_start) / completed
            eta = (n - completed) * avg / 60
            line = (f"[{completed:3d}/{n}] {gene:14s} "
                    f"{r.get('status','?')[:50]} "
                    f"intersect={r.get('n_intersect','?')} ({r.get('_elapsed_s',0):.0f}s) ETA={eta:.0f}min")
            print(line, flush=True)

    print(f"\nDone. Total {time.time()-t_start:.0f}s.")
    print(f"Loci dir: {OUT_DIR}")
    print(f"Log: {LOG_FILE}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
