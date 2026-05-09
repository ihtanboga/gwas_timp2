"""DGIdb GraphQL client — drug-gene interactions by gene symbol."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Iterable

import requests

API = "https://dgidb.org/api/graphql"

QUERY = """
query Genes($names: [String!]!) {
  genes(names: $names) {
    nodes {
      name
      conceptId
      interactions {
        drug { name conceptId approved }
        interactionTypes { type directionality }
        interactionScore
        sources { sourceDbName }
        publications { pmid }
      }
    }
  }
}
"""


def query_genes(symbols: list[str]) -> dict:
    r = requests.post(API, json={"query": QUERY, "variables": {"names": symbols}}, timeout=30)
    r.raise_for_status()
    return r.json()


def annotate_symbols(symbols: Iterable[str], out_path: Path, batch: int = 50) -> Path:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    syms = list(symbols)
    rows: list[dict] = []
    for i in range(0, len(syms), batch):
        chunk = syms[i : i + batch]
        try:
            rows.append({"symbols": chunk, "data": query_genes(chunk)})
        except Exception as e:
            rows.append({"symbols": chunk, "error": str(e)})
    out_path.write_text(json.dumps(rows, indent=2))
    return out_path
