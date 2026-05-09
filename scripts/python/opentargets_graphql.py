"""Open Targets Platform GraphQL client (drug-target annotation)."""
from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Iterable

import requests

API = "https://api.platform.opentargets.org/api/v4/graphql"

QUERY_TARGET = """
query Target($ensemblId: String!) {
  target(ensemblId: $ensemblId) {
    id
    approvedSymbol
    approvedName
    biotype
    proteinIds { id source }
    knownDrugs(size: 50) {
      rows { drug { id name } mechanismOfAction phase status disease { id name } }
    }
    associatedDiseases(size: 50) {
      rows { score disease { id name therapeuticAreas { id name } } }
    }
    tractability {
      label modality value
    }
  }
}
"""


def query_target(ensembl_id: str, timeout: int = 30) -> dict:
    r = requests.post(
        API,
        json={"query": QUERY_TARGET, "variables": {"ensemblId": ensembl_id}},
        timeout=timeout,
    )
    r.raise_for_status()
    return r.json()


def annotate_genes(ensembl_ids: Iterable[str], out_path: Path) -> Path:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    rows = []
    for eid in ensembl_ids:
        try:
            rows.append({"ensembl_gene_id": eid, "data": query_target(eid)})
        except Exception as e:
            rows.append({"ensembl_gene_id": eid, "error": str(e)})
    out_path.write_text(json.dumps(rows, indent=2))
    return out_path


if __name__ == "__main__":
    out = annotate_genes(sys.argv[2:], Path(sys.argv[1]))
    print(out)
