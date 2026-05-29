"""Phase 2A SPEED OVERRIDE: Range-based tar member extraction.

Speed optimization. For each protein:
  1. Get a pre-signed URL from Synapse (1 REST call).
  2. Sniff the tar headers sequentially: 24 × 1 KB range requests, 1 keep-alive Session.
  3. Find only the offset+size of the target chr member.
  4. Fetch that range in a single HTTP request (~25-50 MB).
  5. Gzip decode → polars filter → cis lead → liftover → Aragam DuckDB lookup → Wald.

Expected: ~40-50 MB / protein instead of the 547 MB full tar. ~10x bandwidth savings.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import io
import math
import os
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
import requests
import synapseclient
from pyliftover import LiftOver

ROOT = Path("/Users/apple/Desktop/gwas")
PROTEIN_MAP = ROOT / "data/raw/ukbppp/metadata/olink_protein_map_3k_v1.tsv"
ARAGAM_DB = ROOT / "data/metadata/aragam2022_lookup.duckdb"
OUT_RAW = ROOT / "results/mr/phase2/cad_aragam2022_ukbppp_proteome_raw.tsv"
MANIFEST = ROOT / "logs/phase2_processing_manifest.tsv"

CIS_WINDOW = 500_000
INFO_MIN = 0.8
LOG10P_PRIMARY = -math.log10(5e-8)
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
    "OR", "OR_lci", "OR_uci", "status",
]
MANIFEST_COLS = ["gene", "syn_id", "size_mb", "elapsed_s", "status",
                 "n_cis_total", "n_cis_sig", "wald_p", "OR", "ts"]

_tls = threading.local()
_append_lock = threading.Lock()


# ───────────────────────────── tar range protocol ─────────────────────────────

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


def find_member_in_tar(session: requests.Session, url: str, name_substring: str,
                        max_members: int = 30, header_chunk: int = 4096) -> dict | None:
    """Sequential tar header sniff. URL = pre-signed S3 URL.
    Returns {name, content_offset, size} or None.
    Each iteration: range request 4 KB at the next header offset, parse.
    """
    offset = 0
    for _ in range(max_members):
        end = offset + header_chunk - 1
        r = session.get(url, headers={"Range": f"bytes={offset}-{end}"}, timeout=60)
        if r.status_code not in (200, 206):
            return None
        buf = r.content
        h = _parse_tar_header(buf[:512])
        if h is None:
            return None
        if name_substring in h["name"]:
            return {"name": h["name"], "content_offset": offset + 512, "size": h["size"]}
        # Skip directory entries (size==0); advance one header block
        # Otherwise advance: header(512) + size + padding
        padded = (h["size"] + 511) // 512 * 512
        offset += 512 + padded
    return None


def fetch_range(session: requests.Session, url: str, start: int, length: int) -> bytes:
    end = start + length - 1
    r = session.get(url, headers={"Range": f"bytes={start}-{end}"}, timeout=180, stream=True)
    if r.status_code not in (200, 206):
        raise RuntimeError(f"Range fetch failed: HTTP {r.status_code}")
    chunks = []
    for chunk in r.iter_content(1 << 20):
        if chunk:
            chunks.append(chunk)
    return b"".join(chunks)


# ───────────────────────────── per-protein worker ─────────────────────────────

def _get_resources(token: str, db_path: Path):
    if not hasattr(_tls, "syn"):
        s = synapseclient.Synapse()
        s.login(authToken=token, silent=True)
        _tls.syn = s
        _tls.con = duckdb.connect(str(db_path), read_only=True)
        _tls.lo = LiftOver("hg38", "hg19")
        _tls.session = requests.Session()
        _tls.session.headers.update({"Connection": "keep-alive"})
    return _tls.syn, _tls.con, _tls.lo, _tls.session


def get_presigned_url(syn: synapseclient.Synapse, syn_id: str) -> tuple[str, int]:
    """Return (pre-signed S3 URL, content_size_bytes)."""
    fh_list = syn.restGET(f"/entity/{syn_id}/filehandles")["list"]
    fh = fh_list[0]
    resp = syn._getFileHandleDownload(fileHandleId=fh["id"], objectId=syn_id, objectType="FileEntity")
    return resp["preSignedURL"], int(fh["contentSize"])


def load_panel(map_path: Path) -> pl.DataFrame:
    df = pl.read_csv(map_path, separator="\t")
    cols = ["UKBPPP_ProteinID", "OlinkID", "UniProt", "Panel",
            "HGNC.symbol", "ensembl_id", "chr", "gene_start", "gene_end"]
    df = df.select(cols).rename({"HGNC.symbol": "gene"})
    df = df.filter(pl.col("gene").is_not_null() & (pl.col("gene") != "") & pl.col("chr").is_not_null())
    df = df.with_columns(pl.col("chr").cast(pl.Utf8))
    df = df.filter(pl.col("chr").is_in([str(i) for i in range(1, 23)]))
    return df


def aragam_lookup(con, chrom_int: int, pos: int, ea: str, oa: str) -> dict | None:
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
    return dict(wald_beta=wb, wald_se=wse, wald_z=z, wald_p=p,
                OR=math.exp(wb), OR_lci=math.exp(wb - 1.96 * wse), OR_uci=math.exp(wb + 1.96 * wse))


def _build_syn_id_cache(syn: synapseclient.Synapse) -> dict[str, str]:
    children = list(syn.getChildren("syn51365303", includeTypes=["file"]))
    return {c["name"].split("_", 1)[0]: c["id"] for c in children}


def append_row(path: Path, cols, row) -> None:
    with _append_lock:
        new = not path.exists()
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("a", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
            if new:
                w.writeheader()
            w.writerow({k: row.get(k, "") for k in cols})


def already_done(path: Path, gene: str, completed_set: set) -> bool:
    return gene in completed_set


def load_completed_genes(path: Path) -> set[str]:
    """Read existing TSV and return set of gene names with terminal status."""
    if not path.exists():
        return set()
    done = set()
    with path.open() as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for r in reader:
            status = r.get("status", "")
            # Skip retry on transient errors (download failures, etc.)
            if status in {"OK", "NO_GW_SIG_CIS", "ARAGAM_NOT_FOUND", "NO_SYN_ID", "LIFTOVER_FAIL"} \
               or status.startswith("WEAK_F<") or status.startswith("ALLELE_MISMATCH"):
                done.add(r.get("gene", ""))
    return done


def process_gene(token: str, db_path: Path, panel_row: dict, syn_id_cache: dict[str, str]) -> dict:
    gene = panel_row["gene"]
    chrom = str(panel_row["chr"])
    out: dict = dict(
        gene=gene, uniprot=panel_row.get("UniProt", ""), ensembl_id=panel_row.get("ensembl_id", ""),
        oid=panel_row.get("OlinkID", ""), panel=panel_row.get("Panel", ""), chr=chrom,
        gene_start_hg38=panel_row.get("gene_start", ""), gene_end_hg38=panel_row.get("gene_end", ""),
    )
    t0 = time.time()
    syn_id = syn_id_cache.get(gene)
    if syn_id is None:
        out["status"] = "NO_SYN_ID"
        out["_elapsed_s"] = time.time() - t0
        return out
    try:
        syn, con, lo, sess = _get_resources(token, db_path)

        url, total_size = get_presigned_url(syn, syn_id)
        target_token = f"discovery_chr{chrom}_{gene}"
        member = find_member_in_tar(sess, url, target_token, max_members=30)
        if member is None:
            # Get the URL again and retry (the URL may have expired)
            url, _ = get_presigned_url(syn, syn_id)
            member = find_member_in_tar(sess, url, target_token, max_members=30)
            if member is None:
                out["status"] = f"TAR_MEMBER_NOT_FOUND chr{chrom}"
                out["_elapsed_s"] = time.time() - t0
                return out

        # Fetch the target member content
        gz_bytes = fetch_range(sess, url, member["content_offset"], member["size"])
        # Gunzip + parse
        with gzip.GzipFile(fileobj=io.BytesIO(gz_bytes)) as gz:
            df = pl.read_csv(gz.read(), separator=" ", schema_overrides={"CHROM": pl.Utf8})
        df = df.with_columns(
            pl.col("LOG10P").cast(pl.Float64, strict=False),
            pl.col("GENPOS").cast(pl.Int64, strict=False),
            pl.col("INFO").cast(pl.Float64, strict=False),
        )
        gs, ge = int(panel_row["gene_start"]), int(panel_row["gene_end"])
        cis = df.filter(
            (pl.col("CHROM") == chrom)
            & (pl.col("GENPOS") >= gs - CIS_WINDOW) & (pl.col("GENPOS") <= ge + CIS_WINDOW)
            & (pl.col("LOG10P").is_not_null()) & (pl.col("INFO") >= INFO_MIN)
        )
        out["n_cis_total"] = len(cis)
        sig = cis.filter(pl.col("LOG10P") >= LOG10P_PRIMARY).sort("LOG10P", descending=True)
        out["n_cis_sig"] = len(sig)
        if len(sig) == 0:
            out["status"] = "NO_GW_SIG_CIS"
            out["_elapsed_s"] = time.time() - t0
            return out
        lead = sig.row(0, named=True)
        out["lead_id"] = lead["ID"]; out["lead_pos_hg38"] = int(lead["GENPOS"])
        out["effect_allele"] = lead["ALLELE1"]; out["other_allele"] = lead["ALLELE0"]
        out["eaf"] = float(lead["A1FREQ"])
        out["beta_x"] = float(lead["BETA"]); out["se_x"] = float(lead["SE"])
        out["log10p_x"] = float(lead["LOG10P"])
        out["F_stat"] = (out["beta_x"] / out["se_x"]) ** 2
        out["N_x"] = int(lead["N"])
        if out["F_stat"] < F_MIN:
            out["status"] = f"WEAK_F<{F_MIN}"
            out["_elapsed_s"] = time.time() - t0
            return out

        res = lo.convert_coordinate(f"chr{chrom}", out["lead_pos_hg38"] - 1)
        if not res:
            out["status"] = "LIFTOVER_FAIL"; out["_elapsed_s"] = time.time() - t0; return out
        nc, np_, _, _ = res[0]
        chrom_int = int(nc.replace("chr", ""))
        pos37 = int(np_) + 1
        out["lead_pos_hg19"] = pos37
        a = aragam_lookup(con, chrom_int, pos37, out["effect_allele"], out["other_allele"])
        if a is None:
            out["status"] = "ARAGAM_NOT_FOUND"; out["_elapsed_s"] = time.time() - t0; return out
        out["aragam_marker"] = a["marker"]
        ar_ea, ar_oa = a["effect_allele"], a["other_allele"]
        if ar_ea == out["effect_allele"] and ar_oa == out["other_allele"]:
            sign = 1.0
        elif ar_ea == out["other_allele"] and ar_oa == out["effect_allele"]:
            sign = -1.0
        else:
            out["status"] = f"ALLELE_MISMATCH ukbppp=({out['effect_allele']},{out['other_allele']}) aragam=({ar_ea},{ar_oa})"
            out["_elapsed_s"] = time.time() - t0; return out
        beta_y = float(a["beta"]) * sign
        se_y = float(a["se"])
        out["beta_y"] = beta_y; out["se_y"] = se_y
        out["p_y"] = float(a["p"]); out["aragam_n"] = int(a["n_total"]); out["aragam_meta"] = a["meta_subset"]
        out.update(wald(out["beta_x"], out["se_x"], beta_y, se_y))
        out["status"] = "OK"
    except Exception as e:
        out["status"] = f"ERROR: {type(e).__name__}: {str(e)[:200]}"
    out["_elapsed_s"] = time.time() - t0
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--genes", nargs="+")
    ap.add_argument("--limit", type=int)
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--out", default=str(OUT_RAW))
    args = ap.parse_args()

    out_path = Path(args.out)
    token = os.environ.get("SYNAPSE_AUTH_TOKEN")
    if not token:
        print("ERROR: SYNAPSE_AUTH_TOKEN not set", file=sys.stderr); return 1

    syn_main = synapseclient.Synapse()
    syn_main.login(authToken=token, silent=True)
    panel = load_panel(PROTEIN_MAP)
    if args.genes:
        panel = panel.filter(pl.col("gene").is_in(args.genes))
    if args.limit:
        panel = panel.head(args.limit)
    print(f"Panel proteins: {len(panel)}")
    print(f"Output: {out_path}")
    print(f"Workers: {args.workers}", flush=True)

    print("Synapse syn_id cache...", flush=True)
    syn_id_cache = _build_syn_id_cache(syn_main)
    print(f"  {len(syn_id_cache)} files cached.", flush=True)

    # Resume mode: skip terminal-status genes
    completed = load_completed_genes(out_path)
    print(f"Already with terminal status: {len(completed)} genes → skip", flush=True)
    rows = [r for r in panel.iter_rows(named=True) if r["gene"] not in completed]
    n = len(rows)
    print(f"To process: {n}\n", flush=True)

    completed_count = 0
    start = time.time()
    with ThreadPoolExecutor(max_workers=args.workers) as exe:
        futures = {exe.submit(process_gene, token, ARAGAM_DB, row, syn_id_cache): row["gene"] for row in rows}
        for fut in as_completed(futures):
            gene = futures[fut]
            completed_count += 1
            try:
                r = fut.result()
            except Exception as e:
                r = {"gene": gene, "status": f"WORKER_EXCEPTION: {e}", "_elapsed_s": 0}
            append_row(out_path, OUT_COLS, r)
            manifest_row = {
                "gene": gene, "syn_id": syn_id_cache.get(gene, ""), "size_mb": "",
                "elapsed_s": f"{r.get('_elapsed_s', 0):.1f}", "status": r.get("status", ""),
                "n_cis_total": r.get("n_cis_total", ""), "n_cis_sig": r.get("n_cis_sig", ""),
                "wald_p": r.get("wald_p", ""), "OR": r.get("OR", ""),
                "ts": time.strftime("%Y-%m-%d %H:%M:%S"),
            }
            append_row(MANIFEST, MANIFEST_COLS, manifest_row)
            avg = (time.time() - start) / completed_count
            eta_min = (n - completed_count) * avg / 60
            line = (f"[{completed_count:4d}/{n}] {gene:14s} "
                    f"{'OK p='+format(r['wald_p'],'.2e')+' OR='+format(r['OR'],'.3f') if r.get('status')=='OK' else r.get('status','')[:60]} "
                    f"({r.get('_elapsed_s', 0):.0f}s)  ETA={eta_min:.0f}min")
            print(line, flush=True)

    print(f"\nDone. Total {time.time()-start:.0f}s. Results: {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
