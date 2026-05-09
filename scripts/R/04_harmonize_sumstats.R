#!/usr/bin/env Rscript
# 04_harmonize_sumstats.R
# Sumstats dosyalarını proje standardına göre harmonize eder.
# Kurallar: plan.md §7 + config/analysis_params.yml/harmonization

# Yapılacaklar:
#   1. Header oku, column_maps.yml ile eşle.
#   2. Autosome filtresi.
#   3. Allele check: A/T-C/G palindromik EAF yoksa veya 0.42-0.58 arasında ise drop.
#   4. OR -> log(OR) çevrimi.
#   5. Build belirsizse "manual review" flag.
#   6. variant_id = chr:pos:effect_allele:other_allele (allele alfabetik sıralı). rsID sakla.
#   7. HLA + ABO bölgesi flag.
#   8. Yaz: data/harmonized/<dataset_id>.parquet

suppressPackageStartupMessages({
  library(data.table)
  library(yaml)
  library(here)
  library(arrow)
  library(glue)
  library(MungeSumstats)
})

# TODO: implement
stop("04_harmonize_sumstats.R: implement after Faz 0.")
