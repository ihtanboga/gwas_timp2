#!/usr/bin/env Rscript
# Phase 4C: Multi-protein same-locus cluster pQTL-pQTL coloc.
# D016: if they share the same CAD signal, "unresolved cluster"; when they separate, distinct target.

suppressPackageStartupMessages({
  library(coloc); library(data.table); library(arrow); library(yaml)
})

ROOT <- "/Users/apple/Desktop/gwas"
LOCI_DIR <- file.path(ROOT, "data/loci")
OUT_DIR <- file.path(ROOT, "results/coloc")
SUMMARY_TSV <- file.path(OUT_DIR, "pqtl_pqtl_cluster_coloc.tsv")
SUMMARY_MD <- file.path(OUT_DIR, "pqtl_pqtl_cluster_coloc.md")

PARAMS <- yaml::read_yaml(file.path(ROOT, "config/analysis_params.yml"))
P12 <- as.numeric(PARAMS$coloc$coloc_abf$p12)

# identified clusters
clusters <- list(
  "15q26_FES_FURIN" = c("FES","FURIN"),
  "12_C1S_C1R" = c("C1S","C1R"),
  "1p13_CELSR2_SORT1" = c("CELSR2","SORT1"),
  "2_85M_VAMP5_VAMP8" = c("VAMP5","VAMP8")
)

run_pqtl_pqtl <- function(g1, g2) {
  p1 <- file.path(LOCI_DIR, sprintf("%s__cad_locus.parquet", g1))
  p2 <- file.path(LOCI_DIR, sprintf("%s__cad_locus.parquet", g2))
  if (!file.exists(p1) || !file.exists(p2)) {
    return(list(status = "PARQUET_MISSING"))
  }
  d1 <- as.data.frame(read_parquet(p1))
  d2 <- as.data.frame(read_parquet(p2))
  # SNP matching: chr+pos_grch37+ea_pqtl+oa_pqtl
  m <- merge(d1, d2,
             by = c("chr", "pos_grch37", "ea_pqtl", "oa_pqtl"),
             suffixes = c("_g1","_g2"))
  if (nrow(m) < 100) return(list(status = sprintf("FEW_INTERSECT n=%d", nrow(m))))
  D1 <- list(snp = m$snp_pqtl_g1, beta = m$beta_pqtl_g1, varbeta = m$varbeta_pqtl_g1,
             MAF = m$maf_pqtl_g1, N = mean(m$n_pqtl_g1, na.rm = TRUE), type = "quant")
  D2 <- list(snp = m$snp_pqtl_g1, beta = m$beta_pqtl_g2, varbeta = m$varbeta_pqtl_g2,
             MAF = m$maf_pqtl_g2, N = mean(m$n_pqtl_g2, na.rm = TRUE), type = "quant")
  res <- coloc.abf(D1, D2, p12 = P12)
  return(list(status = "OK", n_intersect = nrow(m),
              PP.H4 = res$summary[["PP.H4.abf"]],
              PP.H3 = res$summary[["PP.H3.abf"]],
              H4_H3 = ifelse(res$summary[["PP.H3.abf"]] > 0,
                             res$summary[["PP.H4.abf"]] / res$summary[["PP.H3.abf"]], NA)))
}

rows <- list()
for (cluster_name in names(clusters)) {
  pair <- clusters[[cluster_name]]
  g1 <- pair[1]; g2 <- pair[2]
  cat(sprintf("\n=== %s : %s ↔ %s ===\n", cluster_name, g1, g2))
  r <- run_pqtl_pqtl(g1, g2)
  if (r$status == "OK") {
    decision <- ifelse(r$PP.H4 >= 0.80 && !is.na(r$H4_H3) && r$H4_H3 >= 5,
                       "shared_causal_likely",
                       ifelse(r$PP.H3 >= 0.80, "distinct_causal_likely", "ambiguous"))
    cat(sprintf("  intersect=%d  PP.H4=%.3f  PP.H3=%.3f  H4/H3=%s  → %s\n",
                r$n_intersect, r$PP.H4, r$PP.H3,
                ifelse(is.na(r$H4_H3), "NA", sprintf("%.1f", r$H4_H3)), decision))
    rows[[cluster_name]] <- list(cluster = cluster_name, g1 = g1, g2 = g2,
                                  n_intersect = r$n_intersect,
                                  PP.H4 = r$PP.H4, PP.H3 = r$PP.H3, H4_H3 = r$H4_H3,
                                  decision = decision)
  } else {
    cat(sprintf("  status=%s\n", r$status))
    rows[[cluster_name]] <- list(cluster = cluster_name, g1 = g1, g2 = g2, status = r$status)
  }
}

dt <- rbindlist(rows, fill = TRUE)
fwrite(dt, SUMMARY_TSV, sep = "\t")

md <- c(
  "# Phase 4C — pQTL-pQTL coloc (multi-protein cluster)",
  "",
  "When two protein targets in the same LD block are MR-positive, do they truly share the same causal variant or are they distinct signals? Rule D016.",
  "",
  "**Interpretation:**",
  "- `shared_causal_likely` (PP.H4 ≥0.80 & H4/H3 ≥5): both proteins are regulated by the same causal variant → **target unresolved**",
  "- `distinct_causal_likely` (PP.H3 ≥0.80): distinct causal variants → each protein is an independent target candidate",
  "- `ambiguous`: neither is clear",
  "",
  "## Cluster results",
  "",
  "| Cluster | Protein 1 | Protein 2 | n_intersect | PP.H4 | PP.H3 | H4/H3 | Decision |",
  "|---------|-----------|-----------|------------:|------:|------:|------:|----------|"
)
for (i in seq_len(nrow(dt))) {
  r <- dt[i]
  md <- c(md, sprintf("| %s | %s | %s | %s | %s | %s | %s | %s |",
                       r$cluster, r$g1, r$g2,
                       ifelse(is.na(r$n_intersect), "—", as.character(r$n_intersect)),
                       ifelse(is.na(r$PP.H4), "—", sprintf("%.3f", r$PP.H4)),
                       ifelse(is.na(r$PP.H3), "—", sprintf("%.3f", r$PP.H3)),
                       ifelse(is.na(r$H4_H3), "—", sprintf("%.1f", r$H4_H3)),
                       ifelse(is.na(r$decision), r$status, r$decision)))
}
writeLines(md, SUMMARY_MD)
cat(sprintf("\nWritten: %s\n%s\n", SUMMARY_TSV, SUMMARY_MD))
