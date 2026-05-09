# coloc.susie summary — fixed v0.3 (decision-label bug repaired + LD QC interpretation)

**Total loci attempted:** 24
**very_strong_susie (PP.H4 >= 0.90):** 12
**strong_susie (PP.H4 0.80–0.90):** 0
**no_coloc_susie (PP.H4 < 0.80, including LD-fragmentation):** 4
**FAIL_LD_mismatch (SuSiE non-convergence):** 8
**WARN_fragmentation_pattern (>=30 cs pairs but PP.H4 ~0):** 4

## Per-locus table

| Gene | abf | susie | LD QC | matched | cs_pq | cs_cad | pairs | max PP.H4 | Interpretation |
|------|-----|-------|-------|---------|------:|-------:|------:|----------:|----------------|
| **APOE** | no_coloc (0.000) | very_strong_susie | OK | 6279 | 7 | 7 | 49 | 1.000 | Multi-causal recovery: PP.H4 = 1.000 from 49 credible-set pairs (cs_pqtl=7, cs_cad=7) |
| **C1R** | very_strong (0.942) | very_strong_susie | OK | 6010 | 3 | 3 | 9 | 1.000 | Multi-causal recovery: PP.H4 = 1.000 from 9 credible-set pairs (cs_pqtl=3, cs_cad=3) |
| **C1S** | very_strong (0.962) | very_strong_susie | OK | 6008 | 3 | 3 | 9 | 1.000 | Multi-causal recovery: PP.H4 = 1.000 from 9 credible-set pairs (cs_pqtl=3, cs_cad=3) |
| **FES** | very_strong (0.989) | very_strong_susie | OK | 6371 | 7 | 7 | 49 | 1.000 | Multi-causal recovery: PP.H4 = 1.000 from 49 credible-set pairs (cs_pqtl=7, cs_cad=7) |
| **FURIN** | no_coloc (0.024) | very_strong_susie | OK | 6350 | 9 | 7 | 63 | 1.000 | Multi-causal recovery: PP.H4 = 1.000 from 63 credible-set pairs (cs_pqtl=9, cs_cad=7) |
| **GALNT2** | very_strong (0.935) | very_strong_susie | OK | 6324 | 10 | 10 | 100 | 1.000 | Multi-causal recovery: PP.H4 = 1.000 from 100 credible-set pairs (cs_pqtl=10, cs_cad=10) |
| **HYOU1** | very_strong (0.971) | very_strong_susie | OK | 5344 | 2 | 8 | 16 | 1.000 | Multi-causal recovery: PP.H4 = 1.000 from 16 credible-set pairs (cs_pqtl=2, cs_cad=8) |
| **PDLIM7** | very_strong (0.931) | very_strong_susie | OK | 5859 | 6 | 6 | 36 | 1.000 | Multi-causal recovery: PP.H4 = 1.000 from 36 credible-set pairs (cs_pqtl=6, cs_cad=6) |
| **TGFB1** | very_strong (0.979) | very_strong_susie | OK | 5077 | 6 | 4 | 24 | 1.000 | Multi-causal recovery: PP.H4 = 1.000 from 24 credible-set pairs (cs_pqtl=6, cs_cad=4) |
| **TIMP2** | very_strong (0.994) | very_strong_susie | OK | 7245 | 8 | 4 | 32 | 1.000 | Multi-causal recovery: PP.H4 = 1.000 from 32 credible-set pairs (cs_pqtl=8, cs_cad=4) |
| **VAMP5** | no_coloc (0.000) | very_strong_susie | OK | 5985 | 5 | 4 | 20 | 1.000 | Multi-causal recovery: PP.H4 = 1.000 from 20 credible-set pairs (cs_pqtl=5, cs_cad=4) |
| **VAMP8** | no_coloc (0.000) | very_strong_susie | OK | 5992 | 8 | 4 | 36 | 1.000 | Multi-causal recovery: PP.H4 = 1.000 from 36 credible-set pairs (cs_pqtl=8, cs_cad=4) |
| **LPA** | no_coloc (0.000) | no_coloc_susie | WARN_fragmentation_pattern | 6692 | 5 | 6 | 30 | 0.000 | Many credible-set pairs (>=30) with PP.H4 ~0 — characteristic credible-set fragmentation pattern under inadequate LD reference; treat as inconclusive, not as evidence against colocalization |
| **PCSK9** | very_strong (1.000) | no_coloc_susie | WARN_fragmentation_pattern | 6841 | 10 | 9 | 90 | 0.000 | Many credible-set pairs (>=30) with PP.H4 ~0 — characteristic credible-set fragmentation pattern under inadequate LD reference; treat as inconclusive, not as evidence against colocalization |
| **PDZK1** | strong (0.858) | no_coloc_susie | WARN_fragmentation_pattern | 497 | 5 | 7 | 40 | 0.005 | Many credible-set pairs (>=30) with PP.H4 ~0 — characteristic credible-set fragmentation pattern under inadequate LD reference; treat as inconclusive, not as evidence against colocalization |
| **PECAM1** | very_strong (0.972) | no_coloc_susie | WARN_fragmentation_pattern | 3868 | 7 | 5 | 40 | 0.000 | Many credible-set pairs (>=30) with PP.H4 ~0 — characteristic credible-set fragmentation pattern under inadequate LD reference; treat as inconclusive, not as evidence against colocalization |
| **ANGPTL4** | no_coloc (0.000) | FAIL_LD_mismatch | FAIL_susie_prior_variance_unreasonable | — | — | — | — | — | SuSiE failed to converge — characteristic LD-mismatch signature; supportive only, not used to upgrade tier |
| **CELSR2** | very_strong (0.999) | FAIL_LD_mismatch | FAIL_susie_prior_variance_unreasonable | — | — | — | — | — | SuSiE failed to converge — characteristic LD-mismatch signature; supportive only, not used to upgrade tier |
| **COL6A3** | very_strong (0.961) | FAIL_LD_mismatch | FAIL_susie_prior_variance_unreasonable | — | — | — | — | — | SuSiE failed to converge — characteristic LD-mismatch signature; supportive only, not used to upgrade tier |
| **FGF5** | very_strong (0.993) | FAIL_LD_mismatch | FAIL_susie_prior_variance_unreasonable | — | — | — | — | — | SuSiE failed to converge — characteristic LD-mismatch signature; supportive only, not used to upgrade tier |
| **FN1** | very_strong (0.983) | FAIL_LD_mismatch | FAIL_susie_prior_variance_unreasonable | — | — | — | — | — | SuSiE failed to converge — characteristic LD-mismatch signature; supportive only, not used to upgrade tier |
| **INHBC** | strong (0.828) | FAIL_LD_mismatch | FAIL_susie_prior_variance_unreasonable | — | — | — | — | — | SuSiE failed to converge — characteristic LD-mismatch signature; supportive only, not used to upgrade tier |
| **LMOD1** | very_strong (0.912) | FAIL_LD_mismatch | FAIL_susie_prior_variance_unreasonable | — | — | — | — | — | SuSiE failed to converge — characteristic LD-mismatch signature; supportive only, not used to upgrade tier |
| **SORT1** | — (—) | FAIL_LD_mismatch | FAIL_susie_prior_variance_unreasonable | — | — | — | — | — | SuSiE failed to converge — characteristic LD-mismatch signature; supportive only, not used to upgrade tier |