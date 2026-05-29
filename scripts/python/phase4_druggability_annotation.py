"""Phase 4H: Druggability annotation for tier candidates.

Annotation sources:
  - Open Targets Platform GraphQL (target.tractability + knownDrugs)
  - ChEMBL REST (target_components__accession; mechanisms; drugs)
  - DGIdb GraphQL (gene-drug interactions)
  - Pharos GraphQL (target development level: Tclin/Tchem/Tbio/Tdark)

Target groups (the list):
  - 5 calibration anchors
  - 5 canonical non-novel
  - 8 underexplored Tier 1B candidates
  - PECAM1 (borderline)
  - C1S/C1R (cluster)
  - FES/FURIN (cluster)

Output: results/prioritization/druggability_annotation.tsv (Supplementary Table)
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import polars as pl
import requests

ROOT = Path("/Users/apple/Desktop/gwas")
GENE_FDR = ROOT / "results/mr/phase2/cad_aragam2022_ukbppp_fdr_gene.tsv"
OUT_TSV = ROOT / "results/prioritization/druggability_annotation.tsv"
OUT_MD = ROOT / "results/prioritization/druggability_annotation.md"

OT_API = "https://api.platform.opentargets.org/api/v4/graphql"
CHEMBL_API = "https://www.ebi.ac.uk/chembl/api/data"
DGIDB_API = "https://dgidb.org/api/graphql"
PHAROS_API = "https://pharos-api.ncats.io/graphql"

TARGETS = {
    "anchor":       ["PCSK9", "LPA", "IL6R", "F2R", "ASGR1"],
    "canonical":    ["APOE", "ANGPTL4", "CELSR2", "FGF5", "GALNT2"],
    "tier1b":       ["FES", "TGFB1", "FN1", "HYOU1", "TIMP2", "LMOD1", "COL6A3", "INHBC"],
    "borderline":   ["PECAM1"],
    "cluster":      ["C1S", "C1R", "FURIN"],   # FES already in tier1b
}


# ─────────────────────────── Open Targets ──────────────────────────────────
OT_QUERY = """
query Target($ensemblId: String!) {
  target(ensemblId: $ensemblId) {
    id approvedSymbol approvedName biotype
    tractability {
      label modality value
    }
    knownDrugs {
      rows {
        drug { id name }
        mechanismOfAction
        phase
        status
      }
    }
  }
}
"""


OT_QUERY_MIN = """query T($e: String!) {
  target(ensemblId: $e) {
    id approvedSymbol approvedName biotype
    tractability { label modality value }
  }
}"""


def opentargets(ensembl_id: str) -> dict:
    """OT GraphQL — try with knownDrugs first, fallback to minimal on HTTP 400 or schema error."""
    try:
        # 1. Full query
        r = requests.post(OT_API, json={"query": OT_QUERY, "variables": {"ensemblId": ensembl_id}}, timeout=30)
        body = r.json() if r.status_code == 200 else {}
        if r.status_code == 200 and not body.get("errors") and body.get("data", {}).get("target"):
            return body["data"]["target"]
        # 2. Minimal fallback (drop knownDrugs)
        r2 = requests.post(OT_API, json={"query": OT_QUERY_MIN, "variables": {"e": ensembl_id}}, timeout=30)
        if r2.status_code != 200:
            return {"error": f"HTTP {r2.status_code} fallback"}
        body2 = r2.json()
        if body2.get("errors"):
            return {"error": f"GraphQL: {body2['errors'][0].get('message','')[:80]}"}
        return body2.get("data", {}).get("target") or {}
    except Exception as e:
        return {"error": str(e)[:120]}


# ─────────────────────────── ChEMBL ────────────────────────────────────────
def chembl_target_by_uniprot(uniprot: str) -> list[dict]:
    try:
        r = requests.get(f"{CHEMBL_API}/target.json",
                          params={"target_components__accession": uniprot, "limit": 20},
                          timeout=30)
        if r.status_code != 200: return []
        return r.json().get("targets", [])
    except Exception:
        return []


def chembl_mechanisms(target_id: str) -> list[dict]:
    try:
        r = requests.get(f"{CHEMBL_API}/mechanism.json",
                          params={"target_chembl_id": target_id, "limit": 20}, timeout=30)
        if r.status_code != 200: return []
        return r.json().get("mechanisms", [])
    except Exception:
        return []


def chembl_drugs(target_id: str) -> list[dict]:
    try:
        r = requests.get(f"{CHEMBL_API}/drug.json",
                          params={"mechanism__target_chembl_id": target_id, "limit": 25},
                          timeout=30)
        if r.status_code != 200: return []
        return r.json().get("drugs", [])
    except Exception:
        return []


def _drug_label(d: dict) -> str | None:
    """Extract a human-readable name from a ChEMBL drug record."""
    syn = d.get("molecule_synonyms") or []
    for s in syn:
        if isinstance(s, dict):
            name = s.get("synonyms") or s.get("molecule_synonym")
            if name and len(name) < 60:
                return name
        elif isinstance(s, str) and s and len(s) < 60:
            return s
    return d.get("molecule_chembl_id")


def chembl_summary(uniprot: str) -> dict:
    targets = chembl_target_by_uniprot(uniprot)
    out = {"chembl_targets": len(targets), "approved_drugs": [], "max_phase_seen": 0.0,
           "mechanism_actions": []}
    for t in targets[:3]:
        tid = t.get("target_chembl_id")
        if not tid:
            continue
        for m in chembl_mechanisms(tid):
            act = m.get("action_type")
            if act and act not in out["mechanism_actions"]:
                out["mechanism_actions"].append(act)
        for d in chembl_drugs(tid):
            try:
                phase = float(d.get("max_phase") or 0)
            except (TypeError, ValueError):
                phase = 0.0
            out["max_phase_seen"] = max(out["max_phase_seen"], phase)
            if phase >= 4:
                name = _drug_label(d)
                if name and name not in out["approved_drugs"]:
                    out["approved_drugs"].append(name)
    return out


# ─────────────────────────── DGIdb ─────────────────────────────────────────
DGIDB_QUERY = """
query G($n: [String!]!) {
  genes(names: $n) {
    nodes {
      name conceptId
      interactions {
        drug { name approved }
        interactionTypes { type directionality }
        sources { sourceDbName }
      }
    }
  }
}
"""


def dgidb(symbols: list[str]) -> dict:
    try:
        r = requests.post(DGIDB_API, json={"query": DGIDB_QUERY, "variables": {"n": symbols}}, timeout=30)
        r.raise_for_status()
        return r.json().get("data", {})
    except Exception as e:
        return {"error": str(e)[:120]}


# ─────────────────────────── Pharos ────────────────────────────────────────
PHAROS_QUERY = """
query T($s: String!) {
  target(q: {sym: $s}) {
    name sym tdl novelty
  }
}
"""


def pharos(symbol: str) -> dict:
    try:
        r = requests.post(PHAROS_API, json={"query": PHAROS_QUERY, "variables": {"s": symbol}}, timeout=30)
        r.raise_for_status()
        return r.json().get("data", {}).get("target") or {}
    except Exception as e:
        return {"error": str(e)[:120]}


# ─────────────────────────── Main ──────────────────────────────────────────
def main() -> int:
    fdr = pl.read_csv(GENE_FDR, separator="\t")
    out_rows = []

    target_set = []
    for group, genes in TARGETS.items():
        for g in genes:
            target_set.append((group, g))

    print(f"Annotating {len(target_set)} targets across 4 sources...\n", flush=True)

    # DGIdb: the whole list in a single call
    dgi_data = dgidb([g for _, g in target_set])
    dgi_map = {n["name"]: n for n in (dgi_data.get("genes", {}).get("nodes") or [])}

    for group, gene in target_set:
        row = fdr.filter(pl.col("gene") == gene)
        ensembl = row[0, "ensembl_id"] if len(row) > 0 else None
        uniprot = row[0, "uniprot"] if len(row) > 0 else None

        # Open Targets
        ot = opentargets(ensembl) if ensembl else {}
        tractability = ot.get("tractability") or []
        modalities = sorted({t.get("modality") for t in tractability if t.get("value") is True})
        ot_drugs = [r["drug"]["name"] for r in (ot.get("knownDrugs", {}).get("rows") or [])
                     if r.get("drug")]
        ot_phase_max = max([r.get("phase") or 0 for r in (ot.get("knownDrugs", {}).get("rows") or [])] + [0])

        # ChEMBL
        cb = chembl_summary(uniprot) if uniprot else {}

        # DGIdb
        dgi = dgi_map.get(gene, {})
        n_dgi_int = len(dgi.get("interactions", []))
        approved_dgi_drugs = [i.get("drug", {}).get("name") for i in dgi.get("interactions", [])
                                if i.get("drug", {}).get("approved")]
        approved_dgi_drugs = [d for d in approved_dgi_drugs if d][:6]

        # Pharos
        ph = pharos(gene)
        pharos_tdl = ph.get("tdl") if isinstance(ph, dict) else None

        out_rows.append({
            "group": group,
            "gene": gene,
            "uniprot": uniprot,
            "ensembl": ensembl,
            "ot_tractable_modalities": ";".join(modalities) if modalities else "",
            "ot_known_drug_count": len(ot_drugs),
            "ot_max_phase": ot_phase_max,
            "ot_top_drugs": ";".join(ot_drugs[:5]),
            "chembl_targets": cb.get("chembl_targets", 0),
            "chembl_approved_drugs": ";".join(cb.get("approved_drugs", [])[:5]),
            "chembl_max_phase": cb.get("max_phase_seen", 0),
            "chembl_action_types": ";".join(cb.get("mechanism_actions", [])[:5]),
            "dgidb_interactions": n_dgi_int,
            "dgidb_approved_drugs": ";".join(approved_dgi_drugs),
            "pharos_tdl": pharos_tdl or "",
            "pharos_novelty": ph.get("novelty") if isinstance(ph, dict) else "",
        })
        print(f"  {group:11s} {gene:8s} OT_modalities={modalities!s:<25s} ChEMBL_phase={cb.get('max_phase_seen',0)}  Pharos_TDL={pharos_tdl}", flush=True)

    df = pl.DataFrame(out_rows)
    OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
    df.write_csv(OUT_TSV, separator="\t")

    # Markdown summary table
    md = ["# Phase 4H — Druggability annotation (Supplementary Table)\n",
          "Sources: Open Targets Platform tractability + known drugs; ChEMBL approved drugs / mechanism action types; DGIdb curated interactions; Pharos target development level (TDL: Tclin > Tchem > Tbio > Tdark).\n",
          "Annotated groups: calibration anchors (5), canonical non-novel (5), Tier 1B underexplored (8), borderline (1), cluster members (3 — C1S/C1R/FURIN; FES already in Tier 1B).\n",
          "## Annotation table\n",
          "| Group | Gene | OT modalities | OT max phase | ChEMBL approved drugs | ChEMBL action | DGIdb (n) | DGIdb approved | Pharos TDL |",
          "|-------|------|---------------|-------------:|------------------------|---------------|----------:|----------------|------------|"]
    for r in out_rows:
        md.append(
            f"| {r['group']} | **{r['gene']}** | "
            f"{r['ot_tractable_modalities'][:35]} | {r['ot_max_phase']} | "
            f"{r['chembl_approved_drugs'][:40]} | {r['chembl_action_types'][:25]} | "
            f"{r['dgidb_interactions']} | {r['dgidb_approved_drugs'][:30]} | "
            f"{r['pharos_tdl']} |"
        )
    md.append("\n## Notes")
    md.append("- **Pharos TDL categories:** Tclin = approved-drug target; Tchem = potent small-molecule binder; Tbio = biology-only; Tdark = relatively unstudied.")
    md.append("- **Open Targets tractability modalities:** small molecule, antibody, PROTAC, etc. — represented if `value=true` in the tractability assessment.")
    md.append("- **PDE5A** (druggable_known_target, directionally_ambiguous) is not in this list because it was not selected for cross-platform annotation in v0.1; will be added if PDE5A is reassessed in v0.2.")
    md.append("- This annotation supports the manuscript framework (drug-target adjudication) but is intentionally light: full prioritization scoring with Tier 1B / Tier 2 weighting is deferred to a follow-up paper.")
    OUT_MD.write_text("\n".join(md))
    print(f"\nOutputs:\n  {OUT_TSV}\n  {OUT_MD}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
