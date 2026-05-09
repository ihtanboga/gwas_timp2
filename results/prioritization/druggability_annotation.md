# Faz 4H — Druggability annotation (Supplementary Table)

Sources: Open Targets Platform tractability + known drugs; ChEMBL approved drugs / mechanism action types; DGIdb curated interactions; Pharos target development level (TDL: Tclin > Tchem > Tbio > Tdark).

Annotated groups: calibration anchors (5), canonical non-novel (5), Tier 1B underexplored (8), borderline (1), cluster members (3 — C1S/C1R/FURIN; FES already in Tier 1B).

## Annotation table

| Group | Gene | OT modalities | OT max phase | ChEMBL approved drugs | ChEMBL action | DGIdb (n) | DGIdb approved | Pharos TDL |
|-------|------|---------------|-------------:|------------------------|---------------|----------:|----------------|------------|
| anchor | **PCSK9** | AB;OC;PR;SM | 0 | CP-122991;HABITROL;DL-8280;ACIDE NALIDIX | INHIBITOR | 13 | ALIROCUMAB;LOMITAPIDE MESYLATE | Tclin |
| anchor | **LPA** | AB;SM | 0 |  |  | 2 | ASPIRIN;ROSUVASTATIN | Tbio |
| anchor | **IL6R** | AB;SM | 0 | CP-122991;HABITROL;DL-8280;ACIDE NALIDIX | INHIBITOR;ANTAGONIST | 13 | SARILUMAB;SATRALIZUMAB;RALOXIF | Tclin |
| anchor | **F2R** | AB;OC;PR;SM | 0 | CP-122991;HABITROL;DL-8280;ACIDE NALIDIX | ANTAGONIST;INHIBITOR | 26 | VORAPAXAR;ASPIRIN;THALIDOMIDE; | Tclin |
| anchor | **ASGR1** | AB;OC;PR;SM | 0 | CP-122991;HABITROL;DL-8280;ACIDE NALIDIX | BINDING AGENT | 14 |  | Tbio |
| canonical | **APOE** | AB;PR;SM | 0 |  |  | 58 | TRIAMCINOLONE;PRAVASTATIN SODI | Tbio |
| canonical | **ANGPTL4** | AB;PR;SM | 0 |  |  | 0 |  | Tbio |
| canonical | **CELSR2** | AB;PR | 0 |  |  | 0 |  | Tbio |
| canonical | **FGF5** | AB | 0 |  |  | 0 |  | Tbio |
| canonical | **GALNT2** | AB;PR;SM | 0 | CP-122991;HABITROL;DL-8280;ACIDE NALIDIX |  | 3 | ATENOLOL;ORLISTAT | Tchem |
| tier1b | **FES** | AB;PR;SM | 0 | CP-122991;HABITROL;DL-8280;ACIDE NALIDIX |  | 4 | DASATINIB ANHYDROUS | Tclin |
| tier1b | **TGFB1** | AB;OC;PR;SM | 0 | CP-122991;HABITROL;DL-8280;ACIDE NALIDIX | INHIBITOR;BINDING AGENT | 59 | INTERFERON ALFA-2B;PIOGLITAZON | Tbio |
| tier1b | **FN1** | AB;OC;PR;SM | 0 | CP-122991;HABITROL;DL-8280;ACIDE NALIDIX | PROTEOLYTIC ENZYME;OTHER; | 13 | DACARBAZINE;OCRIPLASMIN | Tchem |
| tier1b | **HYOU1** | AB;PR | 0 | CP-122991;HABITROL;DL-8280;ACIDE NALIDIX |  | 1 | DABIGATRAN | Tbio |
| tier1b | **TIMP2** | AB;PR | 0 |  |  | 0 |  | Tbio |
| tier1b | **LMOD1** | SM | 0 |  |  | 0 |  | Tbio |
| tier1b | **COL6A3** | AB;OC;PR | 0 | CP-122991;HABITROL;DL-8280;ACIDE NALIDIX | HYDROLYTIC ENZYME | 4 | OCRIPLASMIN;COLLAGENASE CLOSTR | Tbio |
| tier1b | **INHBC** | AB;PR | 0 |  |  | 0 |  | Tbio |
| borderline | **PECAM1** | AB;PR | 0 |  |  | 1 | RESVERATROL | Tbio |
| cluster | **C1S** | AB;OC;PR;SM | 0 | CP-122991;HABITROL;DL-8280;ACIDE NALIDIX | INHIBITOR | 10 | HUMAN C1-ESTERASE INHIBITOR;SU | Tclin |
| cluster | **C1R** |  | 0 | CP-122991;HABITROL;DL-8280;ACIDE NALIDIX |  | 4 |  | Tclin |
| cluster | **FURIN** | AB;PR;SM | 0 | CP-122991;HABITROL;DL-8280;ACIDE NALIDIX |  | 0 |  | Tchem |

## Notlar
- **Pharos TDL kategorileri:** Tclin = approved-drug target; Tchem = potent small-molecule binder; Tbio = biology-only; Tdark = relatively unstudied.
- **Open Targets tractability modalities:** small molecule, antibody, PROTAC, etc. — represented if `value=true` in the tractability assessment.
- **PDE5A** (druggable_known_target, directionally_ambiguous) is not in this list because it was not selected for cross-platform annotation in v0.1; will be added if PDE5A is reassessed in v0.2.
- This annotation supports the manuscript framework (drug-target adjudication) but is intentionally light: full prioritization scoring with Tier 1B / Tier 2 weighting is deferred to a follow-up paper.