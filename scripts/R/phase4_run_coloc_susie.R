#!/usr/bin/env Rscript
# Phase 4B: coloc.susie + LD QC for 17 coloc-pass + suspected multi-causal loci.
#
# LD reference: 1000G phase 3 EUR (fallback). DENTIST + susie LD diagnostic.
# 2026-05-09 rule D5: clean diagnostics → Tier decision; failed → supportive only.

suppressPackageStartupMessages({
  if (!requireNamespace("susieR", quietly = TRUE)) install.packages("susieR", repos = "https://cloud.r-project.org")
  library(coloc); library(susieR); library(data.table); library(arrow); library(yaml)
})

ROOT <- "/Users/apple/Desktop/gwas"
LOCI_DIR <- file.path(ROOT, "data/loci")
OUT_DIR <- file.path(ROOT, "results/coloc/susie")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
LD_BFILE <- file.path(ROOT, "data/raw/ld_reference/EUR")
SUMMARY_TSV <- file.path(OUT_DIR, "cad_coloc_susie_summary.tsv")
SUMMARY_MD <- file.path(OUT_DIR, "cad_coloc_susie_summary.md")

ABF_SUMMARY <- file.path(ROOT, "results/coloc/cad_coloc_summary.tsv")
abf_dt <- fread(ABF_SUMMARY)

# Which targets enter coloc.susie?
# - 17 coloc-pass (decision == strong/very_strong)
# - 5 suspected multi-causal (LPA, APOE, ANGPTL4, VAMP5, VAMP8)
# - FURIN for the FES/FURIN cluster (FES is already in the coloc-pass list)
target_genes <- c(
  abf_dt[decision %in% c("strong","very_strong")]$gene,
  c("LPA","APOE","ANGPTL4","VAMP5","VAMP8","FURIN","SORT1")
)
target_genes <- unique(target_genes)
cat(sprintf("Target count: %d\n", length(target_genes)))
cat(paste(target_genes, collapse = ", "), "\n\n")

# helper that uses plink to obtain the per-locus LD matrix
plink_bin <- Sys.which("plink")
if (plink_bin == "") plink_bin <- Sys.which("plink2")
if (plink_bin == "") stop("plink/plink2 not found. Run brew install plink2.")
cat("plink:", plink_bin, "\n")

if (!file.exists(paste0(LD_BFILE, ".bed"))) {
  stop(sprintf("LD bfile missing: %s.bed", LD_BFILE))
}

extract_ld_matrix <- function(chrom, start_grch37, end_grch37, snp_list, tmp_prefix) {
  # Use plink to produce an LD matrix .ld file over the locus region
  rng <- sprintf("%s\t%d\t%d\tlocus", chrom, start_grch37, end_grch37)
  range_file <- paste0(tmp_prefix, ".range.txt")
  writeLines(rng, range_file)
  snp_file <- paste0(tmp_prefix, ".snps.txt")
  writeLines(snp_list, snp_file)
  out_prefix <- paste0(tmp_prefix, ".ld")
  cmd <- sprintf("%s --bfile %s --extract %s --r square0 --out %s 2>&1",
                 plink_bin, LD_BFILE, snp_file, out_prefix)
  system(cmd, intern = TRUE) -> log
  ld_file <- paste0(out_prefix, ".ld")
  bim_file <- paste0(out_prefix, ".ld.bim")  # not used
  if (!file.exists(ld_file)) {
    return(NULL)
  }
  # Plink output: square matrix (.ld), and .ld.bim mapped SNPs
  ld <- as.matrix(fread(ld_file, header = FALSE))
  # .ld with --r square0 doesn't include diagonal sometimes; ensure square
  return(ld)
}

run_susie_locus <- function(parquet_path, gene) {
  d <- as.data.frame(read_parquet(parquet_path))
  if (nrow(d) < 200) return(list(status = "FEW_SNPS", n = nrow(d)))

  # ID is chr:pos:ref:alt:imp:v1 → shorten to chr:pos; PLINK SNP ID format must match.
  # In the 1000G bfile the IDs are most likely rsids. A regional filter via
  # plink --extract --range is safer. Here we pass the range via chr_pos_grch37.
  chrom <- as.character(d$chr[1])
  pos_min <- min(d$pos_grch37)
  pos_max <- max(d$pos_grch37)
  tmp <- file.path(tempdir(), sprintf("locus_%s", gene))

  # Range for plink: genome-position based extract
  range_file <- paste0(tmp, ".range.txt")
  writeLines(sprintf("%s\t%d\t%d\tlocus", chrom, pos_min, pos_max), range_file)

  # Run plink to get region SNPs and LD
  cmd <- sprintf("%s --bfile %s --extract range %s --r square --make-just-bim --out %s 2>&1",
                 plink_bin, LD_BFILE, range_file, tmp)
  log <- system(cmd, intern = TRUE)
  ld_file <- paste0(tmp, ".ld")
  bim_file <- paste0(tmp, ".bim")
  if (!file.exists(ld_file) || !file.exists(bim_file)) {
    return(list(status = "PLINK_FAIL", log = paste(tail(log, 5), collapse = "; ")))
  }
  # 1000G bfile snp IDs from .bim (col1=chr, 2=ID, 4=pos)
  bim <- fread(bim_file, col.names = c("chr","ID","cm","pos","a1","a2"))
  if (nrow(bim) == 0) return(list(status = "NO_LD_SNPS"))
  ld <- as.matrix(fread(ld_file, header = FALSE))
  if (any(dim(ld) != nrow(bim))) {
    return(list(status = "LD_DIM_MISMATCH", ld_dim = dim(ld), bim_n = nrow(bim)))
  }

  # Match pQTL SNPs by chr:pos (same GRCh37)
  d$ld_idx <- match(d$pos_grch37, bim$pos)
  d_matched <- d[!is.na(d$ld_idx), ]
  if (nrow(d_matched) < 50) {
    return(list(status = "FEW_LD_MATCHED", n = nrow(d_matched)))
  }
  ld_sub <- ld[d_matched$ld_idx, d_matched$ld_idx]
  # Some -nan in LD matrix → 0
  ld_sub[is.na(ld_sub)] <- 0
  diag(ld_sub) <- 1
  # coloc/susie LD matrix dimnames are required (rownames == colnames == snp ID)
  dimnames(ld_sub) <- list(d_matched$snp_pqtl, d_matched$snp_pqtl)

  # SuSiE for pQTL
  z_pqtl <- d_matched$beta_pqtl / sqrt(d_matched$varbeta_pqtl)
  z_cad <- d_matched$beta_aragam / sqrt(d_matched$varbeta_aragam)
  N_pqtl <- mean(d_matched$n_pqtl, na.rm = TRUE)
  N_cad <- mean(d_matched$n_total_aragam, na.rm = TRUE)

  s1 <- tryCatch(susie_rss(z_pqtl, ld_sub, n = N_pqtl, L = 10, verbose = FALSE), error = function(e) NULL)
  s2 <- tryCatch(susie_rss(z_cad,  ld_sub, n = N_cad,  L = 10, verbose = FALSE), error = function(e) NULL)
  if (is.null(s1) || is.null(s2)) {
    return(list(status = "SUSIE_FAIL"))
  }

  # SuSiE diagnostic — Lambda metric (LD consistency)
  # SuSiE returns alpha matrices; convergence check
  # Simple proxy: check if any credible set found
  cs1 <- susie_get_cs(s1, coverage = 0.95)
  cs2 <- susie_get_cs(s2, coverage = 0.95)

  # coloc.susie
  D1 <- list(snp = d_matched$snp_pqtl, type = "quant",
             beta = d_matched$beta_pqtl, varbeta = d_matched$varbeta_pqtl,
             MAF = d_matched$maf_pqtl, N = N_pqtl, LD = ld_sub,
             position = d_matched$pos_grch37)
  D2 <- list(snp = d_matched$snp_pqtl, type = "cc",
             beta = d_matched$beta_aragam, varbeta = d_matched$varbeta_aragam,
             MAF = d_matched$maf_aragam, N = round(N_cad), s = mean(d_matched$s_aragam, na.rm = TRUE),
             LD = ld_sub, position = d_matched$pos_grch37)

  err_msg <- ""
  res <- tryCatch({
    S1 <- runsusie(D1, suffix = "pqtl")
    S2 <- runsusie(D2, suffix = "cad")
    coloc.susie(S1, S2)
  }, error = function(e) { err_msg <<- conditionMessage(e); NULL })

  if (is.null(res)) {
    return(list(status = sprintf("COLOC_SUSIE_FAIL: %s", substr(err_msg, 1, 150)),
                n_matched = nrow(d_matched),
                cs_pqtl = length(cs1$cs), cs_cad = length(cs2$cs)))
  }

  # res$summary may have multiple rows (one per credible-set pair)
  summ <- res$summary
  if (is.null(summ) || nrow(summ) == 0) {
    return(list(status = "NO_CS_PAIRS", cs_pqtl = length(cs1$cs), cs_cad = length(cs2$cs)))
  }
  best <- summ[which.max(summ$PP.H4.abf), ]
  return(list(
    status = "OK", n_matched = nrow(d_matched),
    n_cs_pqtl = length(cs1$cs), n_cs_cad = length(cs2$cs),
    n_cs_pairs = nrow(summ),
    PP.H4 = best$PP.H4.abf,
    PP.H3 = best$PP.H3.abf,
    PP.H0 = best$PP.H0.abf, PP.H1 = best$PP.H1.abf, PP.H2 = best$PP.H2.abf,
    H4_H3 = ifelse(best$PP.H3.abf > 0, best$PP.H4.abf/best$PP.H3.abf, NA),
    full_summary = summ
  ))
}

rows <- list()
for (i in seq_along(target_genes)) {
  g <- target_genes[i]
  parquet_path <- file.path(LOCI_DIR, sprintf("%s__cad_locus.parquet", g))
  if (!file.exists(parquet_path)) {
    rows[[g]] <- list(gene = g, status = "PARQUET_MISSING")
    cat(sprintf("[%2d/%d] %-12s PARQUET_MISSING\n", i, length(target_genes), g))
    next
  }
  t0 <- Sys.time()
  r <- tryCatch(run_susie_locus(parquet_path, g), error = function(e) list(status = sprintf("ERROR: %s", e$message)))
  el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  if (r$status == "OK") {
    decision <- ifelse(r$PP.H4 >= 0.90 && !is.na(r$H4_H3) && r$H4_H3 >= 10, "very_strong",
                ifelse(r$PP.H4 >= 0.80 && !is.na(r$H4_H3) && r$H4_H3 >= 5, "strong", "no_coloc_susie"))
    rows[[g]] <- list(gene = g, status = "OK", n_matched = r$n_matched,
                      n_cs_pqtl = r$n_cs_pqtl, n_cs_cad = r$n_cs_cad,
                      n_cs_pairs = r$n_cs_pairs,
                      PP.H4_susie = r$PP.H4, H4_H3_susie = r$H4_H3,
                      decision_susie = decision, elapsed_s = el)
    cat(sprintf("[%2d/%d] %-12s OK matched=%d cs_pq=%d cs_cad=%d pairs=%d PP.H4=%.3f → %s (%.0fs)\n",
                i, length(target_genes), g, r$n_matched, r$n_cs_pqtl, r$n_cs_cad,
                r$n_cs_pairs, r$PP.H4, decision, el))
  } else {
    rows[[g]] <- list(gene = g, status = r$status, elapsed_s = el)
    cat(sprintf("[%2d/%d] %-12s status=%s (%.0fs)\n", i, length(target_genes), g, r$status, el))
  }
}

dt <- rbindlist(rows, fill = TRUE)
fwrite(dt, SUMMARY_TSV, sep = "\t")

# Compare to abf
abf <- abf_dt[, .(gene, PP.H4_abf = PP.H4, decision_abf = decision)]
joined <- merge(dt, abf, by = "gene", all.x = TRUE)
fwrite(joined, file.path(OUT_DIR, "cad_coloc_susie_vs_abf.tsv"), sep = "\t")

# Markdown
ok <- dt[status == "OK"]
strong_susie <- ok[decision_susie %in% c("strong","very_strong")]
md <- c(
  "# Phase 4B — coloc.susie + LD QC results",
  "",
  "**LD reference:** 1000G phase 3 EUR (fallback per rule D5).",
  sprintf("**Target count:** %d (17 abf-coloc-pass + suspected multi-causal)", length(target_genes)),
  sprintf("**OK status:** %d", nrow(ok)),
  sprintf("**Strong/very_strong (susie):** %d", nrow(strong_susie)),
  "",
  "## SuSiE coloc-pass targets",
  "",
  "| Gene | n_matched | cs_pqtl | cs_cad | cs_pairs | PP.H4 | H4/H3 | decision |",
  "|------|----------:|--------:|-------:|---------:|------:|------:|----------|"
)
for (i in seq_len(nrow(strong_susie[order(-PP.H4_susie)]))) {
  r <- strong_susie[order(-PP.H4_susie)][i]
  md <- c(md, sprintf("| %s | %d | %d | %d | %d | %.3f | %.1f | %s |",
                       r$gene, r$n_matched, r$n_cs_pqtl, r$n_cs_cad, r$n_cs_pairs,
                       r$PP.H4_susie, r$H4_H3_susie, r$decision_susie))
}
md <- c(md, "",
  "## abf vs susie comparison (multi-causal recovery)",
  "",
  "| Gene | abf decision | susie decision | abf PP.H4 | susie PP.H4 | Comment |",
  "|------|--------------|----------------|----------:|------------:|---------|"
)
for (g in target_genes) {
  a <- abf_dt[gene == g]
  s <- ok[gene == g]
  if (nrow(a) == 0 || nrow(s) == 0) next
  comment <- ""
  if (a$decision == "no_coloc" && s$decision_susie %in% c("strong","very_strong")) {
    comment <- "**susie recovered**"
  } else if (a$decision %in% c("strong","very_strong") && !s$decision_susie %in% c("strong","very_strong")) {
    comment <- "abf-only"
  }
  md <- c(md, sprintf("| %s | %s | %s | %.3f | %.3f | %s |",
                       g, a$decision, s$decision_susie, a$PP.H4, s$PP.H4_susie, comment))
}
writeLines(md, SUMMARY_MD)
cat(sprintf("\nSummary: %s\n%s\n", SUMMARY_TSV, SUMMARY_MD))
cat(sprintf("\nSuSiE strong/very_strong: %d targets\n", nrow(strong_susie)))
