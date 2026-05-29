# Cardiovascular protein drug-target adjudication framework

> Multi-tier evidence framework integrating proteome-wide cis-pQTL Mendelian randomization (UKB-PPP × Aragam 2022), single- and multi-causal colocalization, UK-Biobank-free FinnGen R12 replication, deCODE Ferkingstad 2021 cross-platform replication, and orthogonal whole-blood eQTLGen mRNA support.

**Status:** Companion code and analysis outputs for the manuscript (under peer review). Tier results are locked at v0.3.


---

## What this repository contains

This is a **methods + analysis** project (not a discovery-counting paper). The contribution is a **transparent multi-tier adjudication framework** that explicitly distinguishes:

- **Calibration anchors** (PCSK9, LPA, IL6R, F2R, ASGR1) — pre-specified positive controls; not counted as discovery.
- **Canonical non-novel loci** (APOE, ANGPTL4, CELSR2, FGF5, GALNT2) — known CAD/lipid biology recovered.
- **Underexplored Tier 1B candidate targets** (FES, TGFB1, FN1, HYOU1, **TIMP2**, LMOD1, COL6A3, INHBC) — supported through sequential MR → coloc → FinnGen adjudication, with deCODE cross-platform pQTL replication and eQTLGen mRNA support integrated where available.
- **Unresolved multi-protein loci** (C1S/C1R complement; 15q26 FES/FURIN) — locus-level claims only.

**TIMP2** is the underexplored Tier 1B candidate with the **most complete evidence profile** across MR screening, colocalization (coloc.abf + coloc.susie), UKB-free FinnGen replication, deCODE cross-platform pQTL replication, and eQTLGen mRNA support — presented as a candidate for follow-up, **with therapeutic direction unresolved**, not as an established therapeutic target.

---

## Key results (v0.3)

| | n |
|---|---:|
| Panel total analytes | 2,866 |
| OK status analytes | 1,870 |
| OK UniProt-collapsed gene-level targets | 1,858 |
| Gene-level q < 0.05 (BH-FDR) | 107 |
| Tier 1A — calibration anchors recovered | 5 / 5 |
| Tier 1A — canonical non-novel loci | 5 |
| **Tier 1B candidate underexplored** | **8** |
| Tier 2 — borderline / unresolved | 5 |
| Tier 3 — MR-only or suggestive | 1,835 |

Detailed accounting in [`results/prioritization/tier_accounting.tsv`](results/prioritization/tier_accounting.tsv) and the locked tier table in [`results/prioritization/tier_table_DRAFT_v0.3.md`](results/prioritization/tier_table_DRAFT_v0.3.md).

---

## Repository layout

```
.
├── README.md                     ← this file
├── METHODS.md                    ← study methods + data sources
├── LICENSE                       ← MIT
├── environment.yml               ← Python (conda) environment
├── DESCRIPTION                   ← R package dependencies (renv-compatible)
├── Snakefile                     ← end-to-end pipeline orchestration
├── config/                       ← pre-specified decision documents (versioned)
│   ├── data_registry.yml
│   ├── analysis_params.yml
│   ├── column_maps.yml
│   ├── decision_overrides_phase1.yml
│   ├── decision_overrides_phase4.yml
│   ├── special_biology_flags.yml      ← IL6R / APOB / LDLR / PDE5A
│   └── target_gene_exclusions.yml
├── scripts/
│   ├── python/                   ← analysis pipeline
│   └── R/                        ← coloc / coloc.susie / TwoSampleMR validation
├── tests/                        ← R testthat
└── results/
    ├── prioritization/
    │   ├── tier_table_DRAFT_v0.3.{tsv,md}
    │   ├── tier_accounting.tsv
    │   └── druggability_annotation.{tsv,md}
    ├── coloc/
    │   ├── cad_coloc_summary.{tsv,md}                ← coloc.abf
    │   ├── pqtl_pqtl_cluster_coloc.{tsv,md}          ← multi-protein clusters
    │   └── susie/cad_coloc_susie_summary_fixed_v0.3.{tsv,md}
    ├── replication/
    │   ├── finngen_replication.{tsv,md}              ← FinnGen R12 × 3 endpoints
    │   ├── eqtlgen_support.{tsv,md}                  ← orthogonal mRNA
    │   └── decode/decode_replication_*.tsv           ← gene + aptamer level
    └── reports/
        └── literature_overlap_underexplored_candidates.md
```

---

## Reproducibility

### Python environment
```bash
mamba env create -f environment.yml
mamba activate cardioproteome
```

### R environment
```r
install.packages(c("remotes", "BiocManager", "renv"))
remotes::install_github("MRCIEU/TwoSampleMR")
remotes::install_github("MRCIEU/ieugwasr")
install.packages(c("coloc", "susieR", "data.table", "arrow", "yaml"))
```

### External data (must be obtained separately; not in this repo)
- **UKB-PPP cis-pQTL** (Synapse `syn51365303`, requires Synapse account + UKB-PPP terms acceptance).
- **Aragam 2022 CAD GWAS** ([CVDKP](https://www.kp4cd.org/node/973), public download).
- **FinnGen R12** ([finngen.fi](https://www.finngen.fi/en/access_results), public bucket after form).
- **deCODE Ferkingstad 2021** ([decode.com](https://www.decode.com/summarydata/), per-aptamer access after form).
- **eQTLGen Phase I cis-eQTL** ([eqtlgen.org](https://www.eqtlgen.org/cis-eqtls.html), public).
- **1000G Phase 3 EUR LD reference** (PLINK bfile via MRC-IEU mirror).

### Pipeline execution order
1. `scripts/R/00_setup.R` — install + verify dependencies
2. `scripts/python/build_aragam_index.py` — DuckDB index Aragam GWAS
3. `scripts/python/phase2_range_mode.py` — proteome-wide cis-pQTL → CAD MR (HTTP-Range tar member extraction; ~2.5 h with 16 workers)
4. `scripts/python/phase2_dedup_fdr.py` — analyte vs gene-level BH-FDR
5. `scripts/python/phase3_prepare_coloc_loci.py` — ±1 Mb windows for shortlisted candidates
6. `scripts/R/phase3_run_coloc_abf.R` — coloc.abf with p12 sensitivity
7. `scripts/R/phase4_run_coloc_susie.R` — coloc.susie with 1000G EUR LD
8. `scripts/R/phase4_pqtl_pqtl_coloc.R` — multi-protein cluster coloc
9. `scripts/python/phase4_finngen_lookup.py` — FinnGen R12 replication
10. `scripts/python/phase4_decode_replication.py` — deCODE cross-platform
11. `scripts/python/phase4_eqtlgen_support.py` — eQTLGen mRNA support
12. `scripts/python/phase4_druggability_annotation.py` — Open Targets + ChEMBL + Pharos
13. `scripts/python/phase4_tier_table_v03.py` — final tier integration
14. `scripts/python/figures_v03.py` + `tables_v03.py` + `figures_regional_plots.py` — manuscript artefacts

A Snakemake `Snakefile` orchestrates the dependency graph end-to-end.

---

## Key methodological pre-specifications

All decision rules are version-controlled YAML in [`config/`](config/) and were documented before the corresponding downstream analysis layer:

- **coloc.abf priors:** p1 = p2 = 1×10⁻⁴; primary p12 = 5×10⁻⁶; sensitivity p12 ∈ {1×10⁻⁶, 5×10⁻⁶, 1×10⁻⁵, 1×10⁻⁴}. Strong: PP.H4 ≥ 0.80 & H4/H3 ≥ 5. Very strong: PP.H4 ≥ 0.90 & H4/H3 ≥ 10 with PP.H4 ≥ 0.80 stable at p12 = 1×10⁻⁶.
- **Instrument strength tiers:** F ≥ 100 high confidence; F = 30–100 admissible to Tier 1B only with extra-evidence gate (PP.H4 stable + FinnGen + no artefact); F = 10–30 max Tier 2.
- **Multi-protein same-locus policy:** pairwise pQTL-pQTL coloc — shared causal → locus-level claim only (no gene-level target); distinct → independent targets; ambiguous → manual review with cluster flag.
- **Soluble-receptor proxy biology** (IL6R, LDLR; APOB no-cis-pQTL): pre-specified pathway-direction interpretation rather than naïve plasma-protein direction.
- **LD reference (coloc.susie):** UKB EUR preferred when available; 1000G EUR Phase 3 (n = 503) admissible as fallback with mandatory DENTIST / SuSiE-RSS LD-consistency diagnostics — loci with severe mismatch reported as supportive only.
- **Sample-overlap policy:** Aragam 2022 CAD discovery includes UK Biobank in all three sub-streams (Cardiogram / Metabo / Exome); UK-Biobank-free **outcome** replication is FinnGen R12 only (Nikpay 2015 is a subset of Aragam's Cardiogram stream and is not independent). FinnGen addresses sample-overlap and chance findings but does not by itself resolve linkage versus colocalization, which is colocalization's role — evidence is therefore adjudicated sequentially rather than treated as independent converging proof.

See [`config/decision_overrides_phase1.yml`](config/decision_overrides_phase1.yml) and [`config/decision_overrides_phase4.yml`](config/decision_overrides_phase4.yml) for the full rule set.

---

## Reporting

The analysis follows the [STROBE-MR](https://www.strobe-mr.org/) reporting guideline (manuscript and checklist are not included in this repository).

---

## Citation (placeholder)

Tanboğa İH, et al. *A multi-tier evidence framework for cardiovascular protein drug-target adjudication: cis-Mendelian randomization, colocalization, and cross-platform replication.* (Manuscript under review, 2026.)

---

## Acknowledgements

This analysis uses summary statistics from:
- **UKB-PPP** (Sun et al. *Nature* 2023; PMID 37938776)
- **Aragam 2022 / CARDIoGRAMplusC4D** (Aragam et al. *Nat Genet* 2022; PMID 36474045)
- **FinnGen R12** (Kurki et al. *Nature* 2023; PMID 36653562)
- **deCODE Ferkingstad 2021** (Ferkingstad et al. *Nat Genet* 2021; PMID 34857953)
- **eQTLGen Phase I** (Võsa et al. *Nat Genet* 2021; PMID 34475573)

---

## License

[MIT](LICENSE) for code and pipeline materials. Summary-statistics data are subject to the licenses of the respective contributing studies.
