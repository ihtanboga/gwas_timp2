#!/usr/bin/env Rscript
# Python pipeline (phase2) Wald sonuçları vs R/TwoSampleMR Wald karşılaştırması.
# Hocanın D17 kararı: anchors + 20 random hit; tolerans |β_diff| < 1e-6, |se_diff| < 1e-6.

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(TwoSampleMR)
})

set.seed(42)

ROOT <- "/Users/apple/Desktop/gwas"
GENE_FDR <- file.path(ROOT, "results/mr/phase2/cad_aragam2022_ukbppp_fdr_gene.tsv")
OUT_TSV <- file.path(ROOT, "results/mr/phase2/python_vs_R_wald_validation.tsv")
OUT_MD  <- file.path(ROOT, "results/mr/phase2/python_vs_R_wald_validation.md")

stopifnot(file.exists(GENE_FDR))
df <- fread(GENE_FDR)

# Anchor + pilot validation set
anchor_genes <- c("PCSK9","LPA","IL6R","ANGPTL4","SORT1")  # hocanın istediği
# 20 rastgele OK hit (q<0.10 içinden, anchor değil)
candidate <- df[status == "OK" & !gene %in% anchor_genes]
candidate <- candidate[order(q_bh_gene)][1:200]   # top 200 q ranked
random_pick <- sample(seq_len(nrow(candidate)), 20)
random_genes <- candidate$gene[random_pick]

genes <- unique(c(anchor_genes, random_genes))
cat("Test gen sayısı:", length(genes), "\n")
cat("Anchors:", paste(anchor_genes, collapse=", "), "\n")
cat("Random:", paste(random_genes, collapse=", "), "\n\n")

results <- list()
for (g in genes) {
  r <- df[gene == g][1]
  if (nrow(r) == 0) {
    results[[g]] <- list(gene=g, status="NOT_FOUND")
    next
  }

  # TwoSampleMR Wald: tek SNP için exposure ve outcome harmonized data ile mr() çağır.
  # Manuel format:
  exp <- data.frame(
    SNP=r$lead_id, beta.exposure=r$beta_x, se.exposure=r$se_x,
    effect_allele.exposure=r$effect_allele, other_allele.exposure=r$other_allele,
    eaf.exposure=r$eaf, exposure=g, id.exposure=g, mr_keep.exposure=TRUE,
    pval.exposure=10^(-r$log10p_x)
  )
  out <- data.frame(
    SNP=r$lead_id, beta.outcome=r$beta_y, se.outcome=r$se_y,
    effect_allele.outcome=r$effect_allele, other_allele.outcome=r$other_allele,
    eaf.outcome=r$eaf, outcome="CAD", id.outcome="cad_aragam2022", mr_keep.outcome=TRUE,
    pval.outcome=r$p_y
  )
  # Allele zaten Python tarafında harmonize edildi (flip sign uygulandı), bu yüzden
  # action=2 (assume forward strand, no further flipping needed).
  dat <- harmonise_data(exp, out, action=2)
  if (nrow(dat) == 0 || !dat$mr_keep[1]) {
    results[[g]] <- list(gene=g, status="HARMONIZE_FAIL")
    next
  }
  mr_res <- tryCatch(mr(dat, method_list="mr_wald_ratio"), error=function(e) NULL)
  if (is.null(mr_res) || nrow(mr_res) == 0) {
    results[[g]] <- list(gene=g, status="MR_FAIL")
    next
  }
  m <- mr_res[1, ]

  beta_py <- as.numeric(r$wald_beta)
  se_py <- as.numeric(r$wald_se)
  p_py <- as.numeric(r$wald_p)
  beta_R <- as.numeric(m$b)
  se_R <- as.numeric(m$se)
  p_R <- as.numeric(m$pval)

  results[[g]] <- list(
    gene=g, status="OK",
    is_anchor = g %in% anchor_genes,
    beta_python=beta_py, beta_R=beta_R, beta_diff=beta_py - beta_R,
    se_python=se_py, se_R=se_R, se_diff=se_py - se_R,
    p_python=p_py, p_R=p_R,
    pass_beta = abs(beta_py - beta_R) < 1e-6,
    pass_se = abs(se_py - se_R) < 1e-6
  )
}

resdf <- rbindlist(results, fill=TRUE)
fwrite(resdf, OUT_TSV, sep="\t")
cat("\n=== Sonuçlar (", nrow(resdf), "row) ===\n", sep="")
print(resdf[, .(gene, is_anchor, status, beta_diff, se_diff, pass_beta, pass_se)])

n_ok <- sum(resdf$status == "OK", na.rm=TRUE)
n_pass <- sum(resdf$pass_beta & resdf$pass_se, na.rm=TRUE)

# Markdown raporu
md <- c(
  "# Python phase2 Wald vs R/TwoSampleMR Wald karşılaştırması",
  "",
  paste("**Test edilen:**", nrow(resdf), "(5 anchor +", nrow(resdf)-5, "rastgele top hit)"),
  paste("**OK status:**", n_ok),
  paste0("**Bire bir geçti (|β_diff|<1e-6 ve |se_diff|<1e-6):** ", n_pass, "/", n_ok),
  "",
  "## Anchors",
  "",
  "| Gene | β Python | β R | β diff | SE Python | SE R | SE diff | Pass |",
  "|------|----------|-----|--------|-----------|------|---------|------|"
)
for (i in seq_len(nrow(resdf))) {
  rr <- resdf[i]
  if (!isTRUE(rr$is_anchor)) next
  md <- c(md, sprintf(
    "| **%s** | %+0.7f | %+0.7f | %+.2e | %0.7f | %0.7f | %+.2e | %s |",
    rr$gene, rr$beta_python, rr$beta_R, rr$beta_diff, rr$se_python, rr$se_R, rr$se_diff,
    if (isTRUE(rr$pass_beta) && isTRUE(rr$pass_se)) "✅" else "❌"
  ))
}
md <- c(md, "", "## Random hits (top FDR-ranked, ex-anchor)", "",
  "| Gene | β diff | SE diff | Pass |",
  "|------|--------|---------|------|"
)
for (i in seq_len(nrow(resdf))) {
  rr <- resdf[i]
  if (isTRUE(rr$is_anchor)) next
  md <- c(md, sprintf(
    "| %s | %+.2e | %+.2e | %s |",
    rr$gene, ifelse(is.na(rr$beta_diff), NA, rr$beta_diff),
    ifelse(is.na(rr$se_diff), NA, rr$se_diff),
    if (isTRUE(rr$pass_beta) && isTRUE(rr$pass_se)) "✅" else "❌"
  ))
}

writeLines(md, OUT_MD)
cat("\nYazıldı:\n  ", OUT_TSV, "\n  ", OUT_MD, "\n", sep="")

if (n_pass < n_ok) {
  cat("\n⚠️  ", n_ok - n_pass, " satırda Python ↔ R uyumsuzluk var. Coloc'a başlama.\n", sep="")
  quit(status=1)
} else {
  cat("\n✅ Bire bir uyum. Coloc başlanabilir.\n")
}
