"""ChEMBL REST client — approved drugs + mechanism of action by UniProt or gene symbol."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Iterable

import requests

BASE = "https://www.ebi.ac.uk/chembl/api/data"


def target_by_uniprot(uniprot: str) -> list[dict]:
    r = requests.get(f"{BASE}/target.json", params={"target_components__accession": uniprot, "limit": 50}, timeout=30)
    r.raise_for_status()
    return r.json().get("targets", [])


def mechanisms_for_chembl_target(chembl_target_id: str) -> list[dict]:
    r = requests.get(f"{BASE}/mechanism.json", params={"target_chembl_id": chembl_target_id, "limit": 100}, timeout=30)
    r.raise_for_status()
    return r.json().get("mechanisms", [])


def drugs_for_chembl_target(chembl_target_id: str) -> list[dict]:
    r = requests.get(
        f"{BASE}/drug.json",
        params={"mechanism__target_chembl_id": chembl_target_id, "limit": 100},
        timeout=30,
    )
    r.raise_for_status()
    return r.json().get("drugs", [])


def annotate_uniprots(uniprots: Iterable[str], out_path: Path) -> Path:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    rows = []
    for u in uniprots:
        try:
            targets = target_by_uniprot(u)
            entry = {"uniprot": u, "chembl_targets": []}
            for t in targets:
                tid = t.get("target_chembl_id")
                entry["chembl_targets"].append({
                    "target_chembl_id": tid,
                    "target_type": t.get("target_type"),
                    "mechanisms": mechanisms_for_chembl_target(tid) if tid else [],
                    "drugs": drugs_for_chembl_target(tid) if tid else [],
                })
            rows.append(entry)
        except Exception as e:
            rows.append({"uniprot": u, "error": str(e)})
    out_path.write_text(json.dumps(rows, indent=2))
    return out_path
