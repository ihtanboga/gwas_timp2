# Phase 4G — eQTLGen cis-eQTL support (whole blood)

**eQTLGen Phase I (FDR<0.05) cis-eQTL support at the same lead-variant position.**
Same direction (z × β_pQTL > 0): ↑mRNA → ↑protein concordance.
Inverse direction: hint of post-translational regulation or assay artefact.

- Targets tested: 27
- eQTL found: 10
- Concordant direction (mRNA–protein): 7

| Gene | eQTL z | eQTL p | FDR | N | Concordant? | Comment |
|------|-------:|-------:|----:|--:|:-----------:|-------|
| **FES** | +42.1 | 3.27e-310 | 0.00e+00 | 31,172 | ✅ | ↑pQTL & ↑mRNA concordant |
| TGFB1 | — | — | — | — | — | NO_EQTL_FOR_THIS_GENE_BUT_LOCUS_HAS_OTHER |
| FN1 | — | — | — | — | — | NO_EQTL_FOR_THIS_GENE_BUT_LOCUS_HAS_OTHER |
| HYOU1 | — | — | — | — | — | NO_EQTL_FOR_THIS_GENE_BUT_LOCUS_HAS_OTHER |
| **TIMP2** | +25.8 | 2.09e-146 | 0.00e+00 | 26,380 | ✅ | ↑pQTL & ↑mRNA concordant |
| LMOD1 | — | — | — | — | — | NO_EQTL_AT_THIS_VARIANT |
| COL6A3 | — | — | — | — | — | NO_EQTL_AT_THIS_VARIANT |
| INHBC | — | — | — | — | — | NO_EQTL_FOR_THIS_GENE_BUT_LOCUS_HAS_OTHER |
| PECAM1 | — | — | — | — | — | NO_EQTL_AT_THIS_VARIANT |
| PCSK9 | — | — | — | — | — | NO_EQTL_AT_THIS_VARIANT |
| LPA | — | — | — | — | — | NO_EQTL_AT_THIS_VARIANT |
| **IL6R** | -4.4 | 1.11e-05 | 2.87e-02 | 31,300 | ❌ | ↑pQTL & ↓mRNA inverse (post-translational?) |
| F2R | — | — | — | — | — | NO_EQTL_FOR_THIS_GENE_BUT_LOCUS_HAS_OTHER |
| **ASGR1** | -9.6 | 1.07e-21 | 0.00e+00 | 28,503 | ✅ | ↑pQTL & ↑mRNA concordant |
| APOE | — | — | — | — | — | NO_EQTL_AT_THIS_VARIANT |
| ANGPTL4 | — | — | — | — | — | NO_EQTL_FOR_THIS_GENE_BUT_LOCUS_HAS_OTHER |
| CELSR2 | — | — | — | — | — | NO_EQTL_FOR_THIS_GENE_BUT_LOCUS_HAS_OTHER |
| FGF5 | — | — | — | — | — | NO_EQTL_AT_THIS_VARIANT |
| **GALNT2** | +5.7 | 1.27e-08 | 7.07e-05 | 31,182 | ✅ | ↑pQTL & ↑mRNA concordant |
| C1S | — | — | — | — | — | NO_EQTL_FOR_THIS_GENE_BUT_LOCUS_HAS_OTHER |
| **C1R** | +4.5 | 8.06e-06 | 2.10e-02 | 31,256 | ❌ | ↑pQTL & ↓mRNA inverse (post-translational?) |
| **FURIN** | -4.9 | 9.94e-07 | 2.85e-03 | 27,279 | ❌ | ↑pQTL & ↓mRNA inverse (post-translational?) |
| SORT1 | — | — | — | — | — | NO_EQTL_FOR_THIS_GENE_BUT_LOCUS_HAS_OTHER |
| **VAMP5** | +14.8 | 1.77e-49 | 0.00e+00 | 27,071 | ✅ | ↑pQTL & ↑mRNA concordant |
| **VAMP8** | -46.6 | 3.27e-310 | 0.00e+00 | 31,470 | ✅ | ↑pQTL & ↑mRNA concordant |
| **PDLIM7** | -8.3 | 8.13e-17 | 0.00e+00 | 12,218 | ✅ | ↑pQTL & ↑mRNA concordant |
| PDZK1 | — | — | — | — | — | NO_EQTL_FOR_THIS_GENE_BUT_LOCUS_HAS_OTHER |