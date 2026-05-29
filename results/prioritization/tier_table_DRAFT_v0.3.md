# Tier Table — v0.3 (locked; companion to the submitted manuscript)

> **Scope:** Locked v0.3 tier table; companion to the submitted manuscript.

**v0.2 → v0.3 değişiklikleri:**
- **PDLIM7:** Tier 1B'ye PROMOTE YOK; Tier 2 secondary-endpoint-supportive (primary I9_CHD FinnGen p=0.116, post-hoc promotion yok).
- **PECAM1:** Tier 1B-borderline'dan **Tier 2 borderline-conflicted**'a düşürüldü (F=40 + deCODE p=0.78 no PASS + SuSiE no_coloc).
- **PDZK1:** Tier 2 no_finngen_replication (no primary CHD replication; deCODE structurally complex variant).
- **COL6A3:** Tier 1B underexplored kalır; deCODE durumu manuel fix ile güncellenir (allele-orientation unresolved if structurally complex).
- **C1S/C1R:** Tier 2 unresolved complement locus (locus-level claim only).
- **FES:** Tier 1B with 15q26 cluster flag (FES* notation).
- **FURIN:** Tier 3 strong-MR/no-coloc 15q26 cluster.
- **SuSiE LD-FAIL (8 lokus):** explicitly *supportive only*; not used for tier upgrade per D6.
- **deCODE accounting:** gene-level (manuscript main) + aptamer-level (supp) ayrımı yapıldı.

**Tier 1B underexplored kapsamı v0.3:** 8 candidate (FES*, TGFB1, FN1, HYOU1, **TIMP2**, LMOD1, COL6A3, INHBC).
**Most-supported candidate:** TIMP2 (4-source convergent).

## Tier counts (v0.3)

| Tier | n |
|------|---|
| Tier_3_suggestive_q_ge_0.05 | 1751 |
| Tier_3_MR_only_q_lt_0.05 | 83 |
| Tier_1B_candidate_underexplored | 8 |
| Tier_1A_canonical_non_novel | 5 |
| Tier_1A_calibration_anchor | 5 |
| Tier_2_unresolved_locus_complement | 2 |
| Tier_2_borderline_conflicted | 1 |
| Tier_2_secondary_endpoint_supportive | 1 |
| Tier_2_no_finngen_replication | 1 |
| Tier_3_strong_MR_no_coloc_15q26_cluster | 1 |


## Tier 1A — Calibration anchors

| Gene | OR (95% CI) | q | F | abf | susie | deCODE | FinnGen CHD p | Notes |
|------|-------------|---|---|-----|-------|--------|---------------|-------|
| **LPA** | 1.232 (1.210–1.254) | 7.48e-115 | 5378 | 0.000 | no_coloc_susie | NOT_ON_PANEL | 2.75e-20 |  |
| **PCSK9** | 1.244 (1.197–1.292) | 4.10e-26 | 1723 | 1.000 | no_coloc_susie | PASS | 5.12e-26 |  |
| **IL6R** | 0.969 (0.960–0.977) | 3.64e-10 | 20031 | 0.044 | not_run | PASS | 1.88e-06 |  |
| **ASGR1** | 1.122 (1.049–1.200) | 1.73e-02 | 423 | 0.224 | not_run | PASS | 4.45e-03 |  |
| **F2R** | 1.148 (1.053–1.252) | 3.30e-02 | 230 | 0.151 | not_run | NOT_ON_PANEL | 1.60e-01 |  |

## Tier 1A — Canonical non-novel loci

| Gene | OR (95% CI) | q | F | abf | susie | deCODE | FinnGen CHD p | Notes |
|------|-------------|---|---|-----|-------|--------|---------------|-------|
| **CELSR2** | 0.813 (0.792–0.834) | 1.26e-54 | 2570 | 0.999 | FAIL_LD_mismatch | NOT_ON_PANEL | 1.82e-20 |  |
| **APOE** | 0.914 (0.901–0.926) | 2.31e-35 | 9521 | 0.000 | very_strong_susie | PASS | — |  |
| **FGF5** | 1.061 (1.045–1.078) | 1.21e-11 | 7582 | 0.993 | FAIL_LD_mismatch | OK_no_pass | 1.19e-03 |  |
| **GALNT2** | 0.920 (0.890–0.951) | 7.72e-05 | 1567 | 0.935 | very_strong_susie | PASS | 3.42e-03 |  |
| **ANGPTL4** | 0.939 (0.906–0.974) | 1.52e-02 | 1387 | 0.000 | FAIL_LD_mismatch | PASS | — |  |

## Tier 1B — Underexplored candidate targets (deCODE + SuSiE entegre)

| Gene | OR (95% CI) | q | F | abf | susie | deCODE | FinnGen CHD p | Notes |
|------|-------------|---|---|-----|-------|--------|---------------|-------|
| **FES** | 0.640 (0.595–0.690) | 1.39e-29 | 302 | 0.989 | very_strong_susie | NOT_ON_PANEL | 2.92e-05 | 15q26 cluster flag |
| **TGFB1** | 1.244 (1.187–1.305) | 3.43e-17 | 852 | 0.979 | very_strong_susie | OK_no_pass | 5.61e-09 |  |
| **FN1** | 0.899 (0.878–0.921) | 1.78e-15 | 2791 | 0.983 | FAIL_LD_mismatch | PASS | 1.18e-09 |  |
| **HYOU1** | 1.192 (1.129–1.258) | 2.90e-08 | 583 | 0.971 | very_strong_susie | NOT_ON_PANEL | 7.45e-06 |  |
| **TIMP2** | 1.340 (1.207–1.487) | 3.23e-06 | 151 | 0.994 | very_strong_susie | PASS | 2.54e-02 | **most-supported (4-source convergent)** |
| **LMOD1** | 0.868 (0.819–0.921) | 1.37e-04 | 668 | 0.912 | FAIL_LD_mismatch | PASS | 2.61e-02 |  |
| **COL6A3** | 1.310 (1.171–1.465) | 1.37e-04 | 145 | 0.961 | FAIL_LD_mismatch | structurally_complex_unresolved | 5.30e-03 |  |
| **INHBC** | 1.042 (1.023–1.061) | 3.91e-04 | 5807 | 0.828 | FAIL_LD_mismatch | PASS | 1.33e-02 |  |

## Tier 2 — Borderline / conflicted (PECAM1)

| Gene | OR (95% CI) | q | F | abf | susie | deCODE | FinnGen CHD p | Notes |
|------|-------------|---|---|-----|-------|--------|---------------|-------|
| **PECAM1** | 2.149 (1.738–2.657) | 2.53e-10 | 40 | 0.972 | no_coloc_susie | OK_no_pass | 1.85e-08 | F=40 borderline; deCODE no PASS; SuSiE no_coloc |

## Tier 2 — Secondary-endpoint supportive (PDLIM7)

| Gene | OR (95% CI) | q | F | abf | susie | deCODE | FinnGen CHD p | Notes |
|------|-------------|---|---|-----|-------|--------|---------------|-------|
| **PDLIM7** | 0.552 (0.430–0.708) | 1.59e-04 | 31 | 0.931 | very_strong_susie | NOT_ON_PANEL | 1.16e-01 |  |

## Tier 2 — No primary FinnGen I9_CHD replication

| Gene | OR (95% CI) | q | F | abf | susie | deCODE | FinnGen CHD p | Notes |
|------|-------------|---|---|-----|-------|--------|---------------|-------|
| **PDZK1** | 1.213 (1.109–1.327) | 1.09e-03 | 216 | 0.858 | no_coloc_susie | structurally_complex_unresolved | — |  |

## Tier 2 — Unresolved complement locus (12 C1S/C1R)

| Gene | OR (95% CI) | q | F | abf | susie | deCODE | FinnGen CHD p | Notes |
|------|-------------|---|---|-----|-------|--------|---------------|-------|
| **C1R** | 1.107 (1.072–1.142) | 2.90e-08 | 1749 | 0.942 | very_strong_susie | PASS | 6.60e-04 | locus-level claim only |
| **C1S** | 1.072 (1.049–1.096) | 2.90e-08 | 3706 | 0.962 | very_strong_susie | PASS | 3.18e-04 | locus-level claim only |

## Tier 3 — 15q26 FES/FURIN cluster non-coloc-pass member

| Gene | OR (95% CI) | q | F | abf | susie | deCODE | FinnGen CHD p | Notes |
|------|-------------|---|---|-----|-------|--------|---------------|-------|
| **FURIN** | 1.365 (1.293–1.442) | 9.60e-27 | 612 | 0.024 | very_strong_susie | OK_no_pass | — | 15q26 cluster; strong MR no coloc |

## Story line

> *We do not maximize discovery count; we maximize interpretable and clinically credible target prioritization.*

**Underexplored Tier 1B candidate with the most complete evidence profile:** TIMP2 (across MR, coloc.abf, coloc.susie, FinnGen, deCODE cross-platform pQTL replication, and eQTLGen; therapeutic direction unresolved).