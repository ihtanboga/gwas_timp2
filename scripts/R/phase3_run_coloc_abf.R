#!/usr/bin/env Rscript
# Phase 3: coloc.abf primary + sensitivity (D003 revision: p12=5e-6 primary).
#
# Input:  data/loci/<gene>__cad_locus.parquet
# Output: results/coloc/<gene>__cad_coloc_abf.tsv  (per-target detail)
#         results/coloc/cad_coloc_summary.tsv     (master table)
#         results/coloc/cad_coloc_summary.md      (human-readable summary)

suppressPackageStartupMessages({
  if (!requireNamespace("coloc", quietly = TRUE)) install.packages("coloc", repos = "https://cloud.r-project.org")
  library(coloc)
  library(data.table)
  library(arrow)
  library(yaml)
})

ROOT <- "/Users/apple/Desktop/gwas"
LOCI_DIR <- file.path(ROOT, "data/loci")
OUT_DIR  <- file.path(ROOT, "results/coloc")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
SUMMARY_TSV <- file.path(OUT_DIR, "cad_coloc_summary.tsv")
SUMMARY_MD  <- file.path(OUT_DIR, "cad_coloc_summary.md")
PARAMS <- yaml::read_yaml(file.path(ROOT, "config/analysis_params.yml"))

P12_PRIMARY <- as.numeric(PARAMS$coloc$coloc_abf$p12)               # 5e-6
P12_SENS    <- as.numeric(PARAMS$coloc$coloc_abf$sensitivity_p12)   # {1e-6, 5e-6, 1e-5, 1e-4}
P1 <- as.numeric(PARAMS$coloc$coloc_abf$p1)                          # 1e-4
P2 <- as.numeric(PARAMS$coloc$coloc_abf$p2)                          # 1e-4
STRONG <- PARAMS$coloc$evidence_thresholds$strong_pph4               # 0.80
VERY   <- PARAMS$coloc$evidence_thresholds$very_strong_pph4          # 0.90

cat(sprintf("Coloc priors: p1=%.0e, p2=%.0e, p12_primary=%.0e\n", P1, P2, P12_PRIMARY))
cat(sprintf("Sensitivity p12: %s\n", paste(P12_SENS, collapse = ", ")))

run_coloc_abf <- function(loc_path) {
  d <- read_parquet(loc_path)
  if (nrow(d) < 100) return(list(status = "FEW_SNPS", n = nrow(d)))
  d <- as.data.frame(d)
  # coloc.abf for both datasets:
  ds_pqtl <- list(
    snp = d$snp_pqtl, beta = d$beta_pqtl, varbeta = d$varbeta_pqtl,
    MAF = d$maf_pqtl, N = mean(d$n_pqtl, na.rm = TRUE),
    type = "quant"
  )
  s_mean <- mean(d$s_aragam, na.rm = TRUE)
  ds_cad <- list(
    snp = d$snp_pqtl,    # same snp list (already matched)
    beta = d$beta_aragam, varbeta = d$varbeta_aragam,
    MAF = d$maf_aragam, N = round(mean(d$n_total_aragam, na.rm = TRUE)),
    type = "cc", s = s_mean
  )

  # Primary
  prim <- coloc.abf(dataset1 = ds_pqtl, dataset2 = ds_cad,
                    p1 = P1, p2 = P2, p12 = P12_PRIMARY)
  # Sensitivity
  sens <- lapply(P12_SENS, function(p12s) {
    res <- coloc.abf(dataset1 = ds_pqtl, dataset2 = ds_cad,
                     p1 = P1, p2 = P2, p12 = p12s)
    list(p12 = p12s, summary = res$summary)
  })
  list(
    status = "OK",
    n_snps = nrow(d),
    primary = prim$summary,
    sens = sens
  )
}

files <- list.files(LOCI_DIR, pattern = "__cad_locus\\.parquet$", full.names = TRUE)
cat(sprintf("\nLoci files: %d\n", length(files)))

rows <- list()
for (i in seq_along(files)) {
  f <- files[i]
  gene <- sub("__cad_locus\\.parquet$", "", basename(f))
  t0 <- Sys.time()
  r <- tryCatch(run_coloc_abf(f), error = function(e) list(status = sprintf("ERROR: %s", e$message)))
  el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  if (r$status == "OK") {
    s <- r$primary
    sens_pp4 <- sapply(r$sens, function(x) x$summary[["PP.H4.abf"]])
    names(sens_pp4) <- paste0("PPH4_p12_", format(P12_SENS, scientific = TRUE))
    h4_h3 <- ifelse(s[["PP.H3.abf"]] > 0, s[["PP.H4.abf"]] / s[["PP.H3.abf"]], NA_real_)
    decision <- "no_coloc"
    if (s[["PP.H4.abf"]] >= VERY && !is.na(h4_h3) && h4_h3 >= 10) decision <- "very_strong"
    else if (s[["PP.H4.abf"]] >= STRONG && !is.na(h4_h3) && h4_h3 >= 5) decision <- "strong"
    else if (s[["PP.H4.abf"]] >= STRONG) decision <- "strong_low_h4h3"

    out <- list(
      gene = gene, status = "OK", n_snps = r$n_snps,
      PP.H0 = s[["PP.H0.abf"]], PP.H1 = s[["PP.H1.abf"]],
      PP.H2 = s[["PP.H2.abf"]], PP.H3 = s[["PP.H3.abf"]],
      PP.H4 = s[["PP.H4.abf"]],
      H4_H3 = h4_h3, decision = decision,
      elapsed_s = el
    )
    out <- c(out, as.list(sens_pp4))
    # Per-target detail
    detail_path <- file.path(OUT_DIR, sprintf("%s__cad_coloc_abf.tsv", gene))
    fwrite(as.data.table(c(list(gene = gene), out)), detail_path, sep = "\t")
    rows[[gene]] <- out
    cat(sprintf("[%3d/%d] %-12s PP.H4=%.3f H4/H3=%s  decision=%-15s (%.0fs)\n",
                i, length(files), gene, s[["PP.H4.abf"]],
                ifelse(is.na(h4_h3), "NA", sprintf("%.1f", h4_h3)),
                decision, el))
  } else {
    rows[[gene]] <- list(gene = gene, status = r$status, elapsed_s = el)
    cat(sprintf("[%3d/%d] %-12s status=%s (%.0fs)\n", i, length(files), gene, r$status, el))
  }
}

dt <- rbindlist(rows, fill = TRUE)
fwrite(dt, SUMMARY_TSV, sep = "\t")
cat(sprintf("\nSummary TSV: %s\n", SUMMARY_TSV))

# Markdown report
ok <- dt[status == "OK"]
strong <- ok[PP.H4 >= STRONG & H4_H3 >= 5]
verystrong <- ok[PP.H4 >= VERY & H4_H3 >= 10]
md <- c(
  "# Phase 3 — coloc.abf primary results",
  "",
  sprintf("**Priors (collaborator-approved (D003 revised)):** p1=%.0e, p2=%.0e, p12=%.0e", P1, P2, P12_PRIMARY),
  sprintf("**Sensitivity p12:** %s", paste(P12_SENS, collapse = ", ")),
  sprintf("**Thresholds:** strong = PP.H4 ≥%.2f & H4/H3 ≥5, very strong = PP.H4 ≥%.2f & H4/H3 ≥10", STRONG, VERY),
  "",
  "## Counts",
  sprintf("- Total loci: %d", nrow(dt)),
  sprintf("- OK: %d", nrow(ok)),
  sprintf("- **Strong colocalization (PP.H4 ≥ %.2f & H4/H3 ≥ 5):** %d", STRONG, nrow(strong)),
  sprintf("- **Very strong (PP.H4 ≥ %.2f & H4/H3 ≥ 10):** %d", VERY, nrow(verystrong)),
  "",
  sprintf("## Strong / very strong (n=%d)", nrow(strong)),
  "",
  "| Gene | n_snps | PP.H4 | H4/H3 | Decision | PP.H4 @ p12=1e-6 | PP.H4 @ p12=1e-4 |",
  "|------|-------:|------:|------:|----------|-----------------:|-----------------:|"
)
for (i in seq_len(nrow(strong[order(-PP.H4)]))) {
  rr <- strong[order(-PP.H4)][i]
  md <- c(md, sprintf("| %s | %d | %.3f | %.1f | %s | %.3f | %.3f |",
                       rr$gene, rr$n_snps, rr$PP.H4, rr$H4_H3, rr$decision,
                       rr[["PPH4_p12_1e-06"]], rr[["PPH4_p12_1e-04"]]))
}
writeLines(md, SUMMARY_MD)
cat(sprintf("Summary MD: %s\n", SUMMARY_MD))
cat(sprintf("\nStrong: %d, Very strong: %d\n", nrow(strong), nrow(verystrong)))
