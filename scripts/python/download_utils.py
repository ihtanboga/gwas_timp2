"""Download helpers for GWAS / QTL summary statistics.

Strategy:
- UKB-PPP: Synapse + AWS Open Data; pull primary association table first.
  Per-protein full sumstats only when shortlisted.
- deCODE: per-protein file by aptamer ID; never bulk.
- eQTLGen Phase I: cis-eQTL all SNPs file (one shot).
- GTEx v8: tissue-specific cis-eQTL all-pairs by tissue.
- CVDKP datasets: direct HTTPS or AWS S3 endpoints listed on dataset_downloads pages.
- FinnGen R12: Google Cloud public bucket gs://finngen-public-data-r12/.

Never hard-code tokens. Read OPENGWAS_JWT, SYNAPSE_AUTH_TOKEN from env.
"""
from __future__ import annotations

import os
import shutil
from pathlib import Path
from typing import Iterable

import requests
from tqdm import tqdm


def stream_download(url: str, dest: Path, chunk: int = 1 << 20) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    with requests.get(url, stream=True, timeout=60) as r:
        r.raise_for_status()
        total = int(r.headers.get("content-length", 0))
        with open(tmp, "wb") as f, tqdm(total=total, unit="B", unit_scale=True, desc=dest.name) as bar:
            for piece in r.iter_content(chunk_size=chunk):
                if piece:
                    f.write(piece)
                    bar.update(len(piece))
    tmp.rename(dest)
    return dest


def synapse_get(synid: str, dest_dir: Path) -> Path:
    """Download a Synapse entity. Requires SYNAPSE_AUTH_TOKEN env variable."""
    import synapseclient

    syn = synapseclient.Synapse()
    token = os.environ.get("SYNAPSE_AUTH_TOKEN")
    if not token:
        raise RuntimeError("SYNAPSE_AUTH_TOKEN not set")
    syn.login(authToken=token, silent=True)
    dest_dir.mkdir(parents=True, exist_ok=True)
    entity = syn.get(synid, downloadLocation=str(dest_dir))
    return Path(entity.path)


def gcs_public_download(gs_uri: str, dest: Path) -> Path:
    """Public Google Cloud bucket fetch via HTTPS (no gcloud client)."""
    if not gs_uri.startswith("gs://"):
        raise ValueError("expected gs:// URI")
    https_url = "https://storage.googleapis.com/" + gs_uri[len("gs://") :]
    return stream_download(https_url, dest)


def disk_free_gb(path: Path) -> float:
    total, used, free = shutil.disk_usage(str(path))
    return free / 1e9
