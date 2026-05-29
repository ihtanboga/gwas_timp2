# Methods (v0.3 — companion to the submitted manuscript)

## 2.1 Study design and decision documentation

This is a two-sample cis-Mendelian randomization study with multi-tier evidence integration. Decision rules — colocalization priors, instrument-strength tiers, multi-protein same-locus policy, soluble-receptor handling, language and tier-promotion criteria — were documented before the corresponding downstream analysis layer and before final tier assignment, and are versioned in dated configuration files (Supplementary Files: `config/decision_overrides_phase1.yml`, `config/decision_overrides_phase4.yml`, `DECISIONS.md`, `CHANGELOG.md`). The framework is therefore *iterative but documented and outcome-transparent*: each policy was committed prior to the analysis it governs, and the immutable timeline is auditable. We adhered to the STROBE-MR reporting guideline (Supplementary File: `06_strobe_mr_checklist.md`).

## 2.2 Data sources

### 2.2.1 Exposure: UK Biobank Pharma Proteomics Project (UKB-PPP)
We used the European-ancestry discovery cis-pQTL summary statistics from UKB-PPP (Sun et al. 2023, Nature; Olink Explore 3072 panel; n = 54 219 UK Biobank participants; 2 940 protein analytes corresponding to 1 858 UniProt-collapsed testable gene-level protein targets after handling cross-panel duplicate analytes — see §2.10). Files were retrieved from Synapse (project syn51364943, European discovery folder syn51365303). To avoid downloading 1.6 TB of full per-protein .tar archives, we implemented an HTTP Range-based extraction strategy: a Synapse pre-signed S3 URL was queried with sequential Range requests to parse tar headers, locate the chromosome-specific gzipped REGENIE summary file within each protein's archive, and fetch only that member (~25–50 MB per protein). This reduced per-protein bandwidth ~10× and total run time from an estimated >50 hours to ~2.5 hours with 16 parallel workers. UKB-PPP coordinates are GRCh38; the lead-variant identifier embeds the GRCh37 position (used directly for cross-build matching with the outcome).

### 2.2.2 Outcome: Aragam 2022 CAD (CARDIoGRAMplusC4D 2022)
The primary CAD outcome was the European-ancestry primary discovery meta-analysis from Aragam et al. (2022, Nat Genet 54:1803-1815; PMID 36474045): 181 522 CAD cases and 1 165 690 total participants across 11 studies (UK Biobank, CARDIoGRAMplusC4D-1000G, EPIC-CVD, GerMIFs5–7, deCODE, Greek CD cohort, HUNT, MGB Biobank, TIMI). Coordinates are GRCh37. Three sub-meta-analyses ('Cardiogram', 'Metabo', 'Exome') are merged with per-variant retention of the largest effective-case stream. The Aragam summary statistics file (3.12 GB, 20 073 070 variants) was indexed in a DuckDB database keyed on `marker` (chr:pos_A1_A2) and (chr, pos), enabling sub-millisecond region lookup.

### 2.2.3 UKB-free outcome replication: FinnGen R12
For Tier 1B promotion, we required UK-Biobank-free outcome replication using FinnGen R12 (Kurki 2023; n = 500 348 Finnish biobank participants; data release November 2024). Because FinnGen replication is evaluated at the same lead variant, it addresses sample-overlap and chance findings but does not independently resolve linkage to a nearby non-protein causal variant; colocalization is the primary tool for that distinction. We pre-specified three CAD-relevant endpoints for replication:
- **I9_CHD** (Major coronary heart disease event; n_case = 56 650; primary)
- **I9_MI_STRICT** (Myocardial infarction, strict; n_case = 31 666)
- **I9_IHD** (Ischaemic heart disease, wide; n_case = 84 088)

We note that the CARDIoGRAMplusC4D 1000G 2015 (Nikpay) summary statistics, sometimes used as a 'sample-overlap sensitivity' analysis, are **incorporated as one of the three sub-meta-analyses within Aragam 2022** (the 'Cardiogram' stream) and therefore cannot serve as independent replication; FinnGen R12 is the only fully UKB-free replication source in our framework. Nikpay 2015 is reported only as a *concordant subset of Aragam* in supplementary tables.

### 2.2.4 Cross-platform pQTL replication: deCODE Ferkingstad 2021 (pre-specified; completed)
Cross-platform pQTL replication was pre-specified using Ferkingstad et al. (2021, Nat Genet 53:1712-1721; PMID 34857953) plasma proteomics summary statistics (SomaScan platform, n = 35 559 Icelandic participants, 4 907 aptamers). Authenticated form-based access (https://www.decode.com/summarydata/) used the deCODE folder API (`/s3/folder?token=` for listing; `/s3/download?token=&file=` for per-aptamer files), with selective download of only the aptamer files corresponding to candidate targets, lead-variant lookup, and immediate file deletion (per-protein peak disk ~1 GB). Coordinates are GRCh38. This layer tests whether the variant–protein association observed on the UKB-PPP Olink platform replicates on the deCODE SomaScan aptamer platform; it is a cross-platform **pQTL** replication layer, **not** a CAD outcome replication. Replication was defined at the gene level as a same-direction effect estimate together with deCODE p < 0.05 (**PASS**); proteins measured on SomaScan but failing the directional or p-value criterion were labelled **OK_no_pass**, proteins absent from the panel **NOT_ON_PANEL** (treated as not testable rather than failed replication), and candidates with unresolved allele orientation at the lead variant as **structurally complex**. Gene-level and aptamer-level results are reported in `results/replication/decode/`.

### 2.2.5 Orthogonal mRNA support: eQTLGen Phase I
Whole-blood cis-eQTL signals (FDR < 0.05; Võsa 2021, Nat Genet 53:1300-1310; n = 31 684 individuals) were used to test whether the lead pQTL variant also acts as a cis-eQTL on the corresponding gene, providing orthogonal mRNA-level support. eQTLGen positions are GRCh37; the table contains 10 507 664 significant cis-eQTL associations and was indexed via DuckDB.

## 2.3 Variant harmonization

Per dataset we applied:
1. Autosome-only filter (chr 1–22).
2. Allele-pair sanity check; ambiguous allele encodings excluded.
3. Palindromic A/T or C/G variants without effect-allele frequency, or with EAF in [0.42, 0.58], were excluded (per analysis_params.yml/harmonization).
4. OR was converted to log(OR); UKB-PPP REGENIE LOG10P was converted to p (p = 10⁻LOG10P).
5. UKB-PPP (GRCh38) ↔ Aragam (GRCh37) cross-build matching used the embedded GRCh37 position in the UKB-PPP variant ID; pyliftover was used as fallback.
6. Variant identifier standard: `chr:pos:effect_allele:other_allele` (UPPERCASE alleles); rsID retained in parallel.
7. HLA (chr6:28.5–33.5 Mb) and ABO (chr9:136.1–136.2 Mb) flagged but not excluded; these regions are penalized in tier promotion (allow Tier 1 only after manual review).
8. Aragam allele1/allele2 MarkerName conventions (UPPERCASE); Aragam Allele1 column (lowercase) is the effect allele — verified against the README.

### 2.3.1 Directionality anchoring and interpretation
Directionality was anchored to the UKB-PPP pQTL effect allele. The exposure-increasing allele was defined as the allele associated with higher Olink plasma protein abundance. CAD effects in Aragam and FinnGen were harmonized to this same allele, so same-direction replication means that the CAD log-odds effect had the same sign as the discovery MR estimate. For deCODE cross-platform pQTL replication, same direction means that the same allele also increased the corresponding SomaScan-measured protein. Opposite direction across proteomic platforms was not interpreted as a true opposite biological effect by default; it may reflect assay epitope differences, isoform specificity, protein-altering variants, allele-harmonization limitations, or context-specific biology.

## 2.4 Instrument selection (cis-pQTL)

For each protein, we defined a *primary cis window* of ±500 kb around the gene body (GRCh38 from UKB-PPP protein-map metadata), with a *strict* sensitivity window of ±100 kb and a *broad* sensitivity window of ±1 Mb. We applied:

- p < 5×10⁻⁸ for the primary instrument set (relaxed p < 10⁻⁶ for hypothesis-generating only, never primary).
- INFO ≥ 0.8.
- Instrument-strength filter F ≥ 10 (Wald F = β²/SE²).
- For the proteome-wide screen, a single lead cis-pQTL per protein (highest LOG10P within window).
- LD-clumping (r² < 0.001, EUR LD reference) for any future multi-SNP IVW extension; not used in the single-lead Wald primary analysis.
- *trans*-pQTLs were excluded from the primary screen.

We further classified instrument strength into three tiers (Supplementary `analysis_params.yml/instrument_strength_tier_policy`):
- **High confidence:** F ≥ 100 (no extra penalty).
- **Moderate (F = 30–100):** Tier 1B promotion only with PP.H4 ≥ 0.90 stable at p12 = 10⁻⁶ + FinnGen same-direction p < 0.05 + (deCODE or eQTL support if available) + no HLA/ABO/artefact flag.
- **Low (F = 10–30):** Maximum Tier 2; not eligible for Tier 1B.

## 2.5 MR

For single-lead instruments (the proteome-wide primary mode), we computed the Wald ratio
β_MR = β_outcome / β_exposure with first-order delta-method standard error |SE_outcome / β_exposure| (the form implemented by TwoSampleMR for Wald-ratio estimation under strong-instrument assumptions), log-OR scaled to 1 SD genetically-predicted higher protein abundance. Software concordance was verified empirically across 25 representative loci (5 calibration anchors + 20 additional MR-positive loci) using TwoSampleMR (`mr_wald_ratio`), with concordant β and SE estimates; the full validation set, including all five calibration anchors, is provided in Supplementary Table S8.

Multi-SNP IVW with weighted-median, MR-Egger, weighted-mode, MR-PRESSO (≥4 instruments), Steiger directionality, and leave-one-out sensitivities are pre-specified for the next phase but were not invoked in the present single-lead screen.

## 2.6 Multiple testing

Benjamini-Hochberg FDR was applied across all testable proteins (1 870 OK analyte-level; 1 858 unique-gene level after UniProt collapse for cross-panel duplicates; see §2.10). Primary reporting threshold: q < 0.05; suggestive q < 0.10. We report both **analyte-level** and **gene-level** FDR (a small number of proteins — LMOD1, CXCL8, TNF, IDO1 — appear in multiple Olink panels; gene-level collapses on UniProt with the lowest p analyte representing the gene).

## 2.7 Colocalization

### 2.7.1 Single-causal: coloc.abf
For every locus with MR q < 0.10 plus the five pre-specified anchors, we ran `coloc::coloc.abf` (Giambartolomei 2014; coloc v5) on the ±1 Mb window around the lead pQTL with all SNPs (no significance filtering, per coloc documentation). Priors:
- p1 = 1×10⁻⁴, p2 = 1×10⁻⁴.
- **Primary p12 = 5×10⁻⁶** (after explicit collaborator review of Wallace 2020).
- **Sensitivity p12 ∈ {1×10⁻⁶, 5×10⁻⁶, 1×10⁻⁵, 1×10⁻⁴}** reported per locus.

Strong colocalization: PP.H4 ≥ 0.80 and PP.H4/PP.H3 ≥ 5. Very strong: PP.H4 ≥ 0.90 and PP.H4/PP.H3 ≥ 10 with PP.H4 ≥ 0.80 stable at p12 = 1×10⁻⁶.

### 2.7.2 Multiple-causal: coloc.susie
For loci with PP.H3 dominance under coloc.abf (suggesting multi-causal architecture — pre-specified for LPA, APOE, ANGPTL4, FES/FURIN cluster, C1S/C1R cluster, CELSR2/SORT1, VAMP5/VAMP8) and for all coloc.abf-pass loci as confirmation, we additionally ran `coloc::coloc.susie` (Wallace 2021) using `runsusie` with maximum 10 causal variants per dataset. The LD reference panel was 1000 Genomes Phase 3 European-ancestry PLINK bfile (n = 503; via MRC-IEU mirror), with LD matrices computed per locus by PLINK 1.9 `--r square --make-just-bim`. Per the collaborator decision (Phase 4 override), where UK Biobank EUR LD is unavailable, 1000G EUR is acceptable as a *fallback* with explicit DENTIST and SuSiE-RSS LD-consistency diagnostics; loci with severe LD-inconsistency are reported as *supportive only* and may not be promoted to Tier 1.

### 2.7.3 pQTL-pQTL coloc for multi-protein same-locus clusters
For genes within ±250 kb (or LD r² ≥ 0.6 between lead pQTLs) co-occurring in the q < 0.10 shortlist, we ran pairwise pQTL-pQTL `coloc.abf`. Outcomes:
- **Shared causal likely** (PP.H4 ≥ 0.80, H4/H3 ≥ 5): the locus is reported at the **locus level**; gene-level target claims are not made.
- **Distinct causal likely** (PP.H3 ≥ 0.80): both proteins evaluated as independent candidates.
- **Ambiguous:** intermediate; manual review pending SuSiE/conditional analysis.

## 2.8 Special-biology flags (pre-specified)

Three proteins required pre-specified special interpretation rules (Supplementary `config/special_biology_flags.yml`):

- **IL6R** (`soluble_receptor_shedding_proxy`): The lead cis-pQTL at IL6R is rs2228145 (Asp358Ala), which increases plasma soluble IL-6R (the Olink-measured analyte) while reducing membrane IL6R signalling. The "naive" plasma direction is therefore inverse to the pharmacologically-relevant pathway direction; the protective direction in MR (lower plasma sIL-6R levels not associated with reduced CAD) is biologically consistent with tocilizumab-like blockade. Drug-target inference is made using **pathway direction**, not naive plasma direction.
- **APOB** (`no_gws_cis_pqtl_in_ukbppp_olink`): The Olink Inflammation_II APOB analyte does not yield a genome-wide-significant cis-pQTL in UKB-PPP (best LOG10P in the chr2 region = 5.3). APOB is therefore reported as **not testable on the current Olink assay**; we did not relax thresholds to rescue an instrument. SomaScan APOB will be evaluated where available.
- **LDLR** (`soluble_receptor_not_membrane_activity`): Plasma LDLR Olink analyte likely reflects the soluble/shed receptor and is not interpretable as hepatic membrane LDLR uptake activity (the actual target of statins/PCSK9 inhibitors). Drug-target inference for LDLR requires lipid-trait directional consistency + GTEx liver eQTL support + CAD coloc + cross-platform replication.

A fourth target (**PDE5A**) is flagged `approved_drug_target_druggable_known` with additional `directionally_ambiguous` flag: an approved drug exists (sildenafil, tadalafil — for non-cardiovascular indications) but the cardiovascular target claim is not literature-validated; the MR direction (higher plasma PDE5A, lower CAD) is inverse to a naive PDE5-inhibition interpretation. PDE5A is **not** counted as a calibration anchor; reassessment after coloc + deCODE + eQTL/literature.

## 2.9 Tier definitions

Tier assignments were pre-specified prior to results inspection:

- **Tier 1A — Calibration anchors:** PCSK9, LPA, IL6R, F2R, ASGR1 — pre-specified positive controls; **NOT** counted as novel discovery.
- **Tier 1A — Canonical non-novel loci:** APOE, ANGPTL4, CELSR2, FGF5, GALNT2 — known CAD/lipid/BP loci with target-level support; **NOT** counted as novel discovery.
- **Tier 1B — Underexplored candidate targets:** MR-coloc-FinnGen supported underexplored proteins, with deCODE cross-platform pQTL replication and eQTLGen mRNA support integrated where available. Eligibility: q < 0.05 + coloc.abf strong/very_strong (or coloc.susie pass) + FinnGen I9_CHD same-direction p < 0.05 + (preferred deCODE / eQTL support).
- **Tier 1B-borderline:** F = 30–100 candidates passing extra-evidence gate (PP.H4 stable at p12 = 1×10⁻⁶, FinnGen replication, no artefact flag).
- **Tier 2 — Unresolved locus-level signals:** Multi-protein clusters with shared causal likely (gene-level claim not made; locus-level claim only). Examples: 12 C1S/C1R complement; 15q26 FES/FURIN.
- **Tier 2 — Other suggestive:** MR-positive but coloc weak/no, or replication missing.
- **Tier 3:** MR-only (coloc and replication missing or failed); hypothesis-generating only.

### 2.9.1 Sequential evidence adjudication
Because the primary MR screen used one lead cis-pQTL per protein, the Wald estimate and single-causal colocalization should not be interpreted as statistically independent evidence streams. The Wald estimate screens whether the protein-increasing allele is associated with CAD risk, whereas colocalization evaluates whether the regional protein and CAD association patterns are consistent with a shared local genetic signal rather than linkage to a nearby variant. Similarly, FinnGen replication provides UKB-free outcome replication of the lead-variant direction and helps mitigate sample-overlap and chance findings, but it does not independently resolve the colocalization-versus-linkage problem when assessed at the same lead variant. We therefore interpret the framework as sequential evidence adjudication rather than independent causal proof. The inferential hierarchy was: (i) gene-level MR q-value as the discovery screen; (ii) coloc.abf as the primary locus-level sharing test; (iii) FinnGen I9_CHD as the UKB-free outcome replication layer; (iv) deCODE SomaScan as the cross-platform pQTL replication layer; and (v) eQTLGen whole-blood cis-eQTL as orthogonal mRNA support.

## 2.10 Cross-panel duplicate analyte handling

Eight Olink target analytes appear in multiple Olink Explore panels (Cardiometabolic_II, Inflammation_II, Neurology_II, Oncology_II): LMOD1, CXCL8, TNF, IDO1, IL6, SCRIB (4 panels each); NPPB, IL12B (2 panels each). We report both **analyte-level** FDR (all analytes treated independently; n_test = 1 870) and **gene-level** FDR (UniProt-collapsed, lowest p analyte representing the gene; n_test = 1 858). Cross-panel concordance was assessed for direction agreement; for genes used in tier assignment, gene-level FDR was used as the primary reference.

## 2.11 Reproducibility and software

All analyses are scripted (R 4.5.2 with TwoSampleMR 0.7.5, coloc, susieR; Python 3.14 with polars, duckdb, synapseclient, pyliftover) with deterministic seeds. The full pipeline, configuration files, and tier-accounting reconciliation tables are provided in this repository. Disk and bandwidth optimization required pre-built DuckDB indices (Aragam, FinnGen R12 × 3 endpoints, eQTLGen) and HTTP-range-based selective extraction from UKB-PPP and deCODE source archives; full instructions are in Supplementary File `disk_management.md`.
