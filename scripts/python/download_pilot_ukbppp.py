"""Download pilot positive-control protein .tar files from UKB-PPP European discovery."""
from __future__ import annotations

import json
import os
import sys
import time
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

import synapseclient

PILOT_SYN_IDS = {
    "LPA": "syn52361776",
    "IL6R": "syn51470461",
    "APOB": "syn52361466",
    "ANGPTL3": "syn51468817",
    "ANGPTL4": "syn51468799",
    "LDLR": "syn51469717",
    "SORT1": "syn51469328",
}


def main() -> int:
    token = os.environ.get("SYNAPSE_AUTH_TOKEN")
    if not token:
        print("ERROR: SYNAPSE_AUTH_TOKEN not set", file=sys.stderr)
        return 1
    out_dir = Path("data/raw/ukbppp/european")
    out_dir.mkdir(parents=True, exist_ok=True)
    syn = synapseclient.Synapse()
    syn.login(authToken=token, silent=True)
    log = Path("logs/ukbppp_pilot_download.log")
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("a") as fh:
        fh.write(f"\n=== {time.strftime('%Y-%m-%d %H:%M:%S')} ===\n")
        for gene, sid in PILOT_SYN_IDS.items():
            t0 = time.time()
            entity = syn.get(sid, downloadLocation=str(out_dir))
            sz = os.path.getsize(entity.path) / 1e6
            line = f"{gene:8s} {sid} {sz:7.1f} MB  {time.time() - t0:6.0f}s"
            print(line, flush=True)
            fh.write(line + "\n")
            fh.flush()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
