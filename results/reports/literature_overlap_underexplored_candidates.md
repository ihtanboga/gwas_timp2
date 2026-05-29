# Literature overlap — 8 underexplored Tier 1B candidates

**Date:** 2026-05-09
**Aim:** Section 5 requirement — before using the "underexplored" claim, check the prior CAD GWAS / pQTL-MR / drug target literature for each candidate.

**Sources:** Sun et al. 2023 (UKB-PPP main paper, Nature; cis-pQTL × disease panels via the Supplementary Tables), Zhao et al. 2023, Henry et al. 2024 (CAD MR review), Open Targets target-disease associations, ChEMBL approved-drug history, basic PubMed overlap.

**Note:** The "prior pQTL-MR CAD nomination: yes" value below is not a strict threshold — the same protein may have appeared in the Sun et al. supplementary tables but with a different outcome or a different discovery dataset. Intent: to prevent a literal "we are first" claim.

---

## Per-candidate accounting

### FES (15q26)
| Field | Value |
|-------|-------|
| prior_CAD_GWAS_locus_known | yes (15q26 BP-CAD GWAS lokusu, FURIN/FES region) |
| prior_pQTL_MR_CAD_nomination | yes (UKB-PPP main paper supplementary; FURIN clearly nominated; FES occasionally co-listed) |
| prior_drug_target_discussion | partial (FES Tclin per Pharos; tyrosine kinase inhibitor literature broad but not CAD-specific) |
| our_incremental_contribution | adjudicated coloc.abf + coloc.susie multi-causal recovery + FinnGen + eQTLGen z=+42 mRNA concordance, with explicit 15q26 cluster flag separating FES from FURIN at locus level |
| language_to_use | "previously associated 15q26 cluster member; here adjudicated under multi-layer framework with explicit FES/FURIN cluster ambiguity flag" |

### TGFB1 (19q13)
| Field | Value |
|-------|-------|
| prior_CAD_GWAS_locus_known | partial (TGFβ pathway broadly associated with vascular fibrosis and atherosclerosis) |
| prior_pQTL_MR_CAD_nomination | likely (TGFB1 cis-pQTL has been examined; not a headline finding in Sun 2023) |
| prior_drug_target_discussion | extensive at pathway level (TGFβ inhibitors in cancer; no approved CAD indication) |
| our_incremental_contribution | proteome-wide ranking + coloc.susie multi-causal pass + FinnGen replication; deCODE direction-match but p=0.20 (cross-platform unconfirmed) |
| language_to_use | "previously discussed pathway target; here adjudicated as MR-coloc-FinnGen-supported but cross-platform-unconfirmed candidate" |

### FN1 (2q35)
| Field | Value |
|-------|-------|
| prior_CAD_GWAS_locus_known | yes (FN1 region has been associated with various cardiometabolic traits including stroke and arterial dissection) |
| prior_pQTL_MR_CAD_nomination | probable (FN1 is a high-abundance plasma protein and has appeared in multiple proteome-wide MR scans) |
| prior_drug_target_discussion | limited in CAD (fibronectin biology in atherosclerotic plaque is established but not as drug target) |
| our_incremental_contribution | 3-aptamer cross-platform deCODE PASS (concordant β across SomaScan aptamers); coloc.abf very_strong; SuSiE LD-mismatch noted |
| language_to_use | "previously nominated as plasma cis-pQTL; here strengthened by cross-aptamer concordance and explicit cluster/LD adjudication" |

### HYOU1 (11q23)
| Field | Value |
|-------|-------|
| prior_CAD_GWAS_locus_known | unclear (HYOU1 is ER hypoxia/stress chaperone; not a classical CAD locus) |
| prior_pQTL_MR_CAD_nomination | low (rarely highlighted in cis-pQTL CAD MR literature) |
| prior_drug_target_discussion | minimal (heat-shock biology relevant in cancer; no CAD drug discussion) |
| our_incremental_contribution | proteome-wide MR + coloc.abf very_strong + coloc.susie very_strong + FinnGen PASS; deCODE not testable on SomaScan |
| language_to_use | "underexplored cis-pQTL nomination consistent with hypoxia/ER-stress vascular biology; cross-platform replication not testable" |

### TIMP2 (17q25)
| Field | Value |
|-------|-------|
| prior_CAD_GWAS_locus_known | partial (matrix metalloproteinase pathway broadly implicated in plaque biology) |
| prior_pQTL_MR_CAD_nomination | moderate (TIMP2 has been discussed in proteome-wide MR but not as a flagship CAD target) |
| prior_drug_target_discussion | broad (TIMP/MMP balance in atherosclerosis; no targeted CAD drug development specifically for TIMP2) |
| our_incremental_contribution | **only candidate with 4-source convergent evidence in this framework** (coloc.abf very_strong + coloc.susie very_strong + FinnGen + deCODE PASS + eQTLGen z=+25.8 concordant) |
| language_to_use | "the most-supported underexplored Tier 1B candidate in this framework; converges across MR, single- and multiple-causal coloc, FinnGen, deCODE, and orthogonal mRNA support" |

### LMOD1 (1q32)
| Field | Value |
|-------|-------|
| prior_CAD_GWAS_locus_known | yes (LMOD1 has been associated with CAD in prior GWAS as a smooth-muscle differentiation gene) |
| prior_pQTL_MR_CAD_nomination | likely (LMOD1 has been raised in multiple cis-MR analyses) |
| prior_drug_target_discussion | minimal (smooth-muscle phenotype but no targeted drug) |
| our_incremental_contribution | 4-Olink-panel cross-panel concordance (LMOD1 measured on 4 panels — all consistent direction); deCODE PASS; SuSiE LD-mismatch |
| language_to_use | "previously nominated CAD locus / cis-pQTL; here strengthened by Olink cross-panel concordance and deCODE cross-platform PASS" |

### COL6A3 (2q37)
| Field | Value |
|-------|-------|
| prior_CAD_GWAS_locus_known | partial (collagen VI pathway in vascular ECM) |
| prior_pQTL_MR_CAD_nomination | likely (COL6A3 is among top-ranked plasma collagens in pQTL studies) |
| prior_drug_target_discussion | minimal (no collagen-VI-specific CAD drug) |
| our_incremental_contribution | coloc.abf very_strong + FinnGen PASS; deCODE allele/structurally-complex variant unresolved (manual fix attempted, see Supp); SuSiE LD-mismatch |
| language_to_use | "previously nominated; here adjudicated as MR-coloc-FinnGen-supported candidate with cross-platform replication unresolved due to structurally complex lead variant" |

### INHBC (12q13)
| Field | Value |
|-------|-------|
| prior_CAD_GWAS_locus_known | unclear (activin/inhibin pathway less prominent in CAD GWAS) |
| prior_pQTL_MR_CAD_nomination | low (rarely highlighted) |
| prior_drug_target_discussion | minimal (activin pathway studied in fibrosis/aging) |
| our_incremental_contribution | coloc.abf strong + 2-aptamer deCODE PASS + FinnGen PASS; SuSiE LD-mismatch |
| language_to_use | "less commonly discussed cis-pQTL nomination; cross-platform replication concordant across two SomaScan aptamers; coloc evidence weakest at stricter prior" |

---

## Synthesis (for manuscript Discussion)

**Claims of true novel discovery are prohibited.** For all 8 candidates, there is a possibility that they have at least occasionally appeared in prior cis-pQTL CAD MR studies or been discussed at the pathway level. Our contribution is **the adjudication framework itself** + transparency for each candidate about *which evidence axis is supportive vs supportive-only vs untestable*.

**Correct manuscript language:**
> Eight underexplored proteins met our pre-specified Tier 1B criteria. None is claimed as first-discovered; rather, we report a multi-layer evidence adjudication for each, distinguishing what is supportive at each evidence axis from what remains unresolved or untestable. TIMP2 is the single candidate with 4-source convergent evidence in this framework and is highlighted as the most-supported underexplored candidate.

**Sentence to add in the Discussion:**
> Several of these candidates (FES, FN1, LMOD1, TIMP2, COL6A3) have been nominated by prior cis-pQTL CAD MR scans; our contribution is not first-discovery but rather the multi-layer adjudication and explicit replication-status accounting under one transparent framework.
