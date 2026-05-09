# Snakefile — cardioproteome MR + coloc pipeline
# Aşamalı, manuel-friendly. Tek bir `snakemake all` ile sırayla yürür.
# Faz 0 / 1 manuel başlatılır; Faz 2+ tüm registry üzerinde otomatik.

configfile: "config/data_registry.yml"
PARAMS = "config/analysis_params.yml"

PRIMARY_OUTCOME = config["project"]["primary_outcome"]

rule all:
    input:
        "results/reports/final_report.html"

rule download_metadata:
    output:
        "data/metadata/access_log.md"
    shell:
        "Rscript scripts/R/01_download_metadata.R"

rule build_pqtl_instruments:
    input:
        registry="config/data_registry.yml",
        params=PARAMS
    output:
        "data/instruments/ukbppp_pqtl_primary.parquet"
    shell:
        "Rscript scripts/R/02_build_instruments_pqtl.R"

rule build_eqtl_instruments:
    input:
        registry="config/data_registry.yml",
        params=PARAMS
    output:
        "data/instruments/eqtlgen_phase1_cis.parquet"
    shell:
        "Rscript scripts/R/03_build_instruments_eqtl.R"

rule harmonize_outcome:
    input:
        registry="config/data_registry.yml",
        params=PARAMS
    output:
        "data/harmonized/{outcome}.parquet"
    shell:
        "Rscript scripts/R/04_harmonize_sumstats.R --outcome {wildcards.outcome}"

rule extract_outcome_assoc:
    input:
        instruments="data/instruments/ukbppp_pqtl_primary.parquet",
        outcome="data/harmonized/{outcome}.parquet"
    output:
        "data/harmonized/ukbppp_pqtl__{outcome}.parquet"
    shell:
        "Rscript scripts/R/05_extract_outcome_associations.R --outcome {wildcards.outcome}"

rule run_mr:
    input:
        "data/harmonized/ukbppp_pqtl__{outcome}.parquet"
    output:
        "results/mr/ukbppp_pqtl__{outcome}_mr.tsv"
    shell:
        "Rscript scripts/R/06_run_mr.R --outcome {wildcards.outcome}"

rule run_sensitivity:
    input:
        "results/mr/ukbppp_pqtl__{outcome}_mr.tsv"
    output:
        "results/mr/ukbppp_pqtl__{outcome}_sensitivity.tsv"
    shell:
        "Rscript scripts/R/07_run_sensitivity.R --outcome {wildcards.outcome}"

rule prepare_coloc:
    input:
        mr=f"results/mr/ukbppp_pqtl__{PRIMARY_OUTCOME}_mr.tsv"
    output:
        directory("data/loci/coloc_inputs")
    shell:
        "Rscript scripts/R/08_prepare_coloc_loci.R"

rule run_coloc_abf:
    input:
        "data/loci/coloc_inputs"
    output:
        "results/coloc/cad_coloc_abf_results.tsv"
    shell:
        "Rscript scripts/R/09_run_coloc_abf.R"

rule run_coloc_susie:
    input:
        "data/loci/coloc_inputs",
        "results/coloc/cad_coloc_abf_results.tsv"
    output:
        "results/coloc/cad_coloc_susie_results.tsv"
    shell:
        "Rscript scripts/R/10_run_coloc_susie.R"

rule replication:
    input:
        "results/coloc/cad_coloc_abf_results.tsv"
    output:
        "results/replication/secondary_outcomes_results.tsv"
    shell:
        "Rscript scripts/R/11_replication_secondary_outcomes.R"

rule drug_annotation:
    input:
        "results/replication/secondary_outcomes_results.tsv"
    output:
        "results/prioritization/target_annotations.tsv"
    shell:
        "Rscript scripts/R/12_drug_annotation.R"

rule prioritize:
    input:
        "results/prioritization/target_annotations.tsv"
    output:
        "results/prioritization/target_shortlist.tsv",
        "results/prioritization/tier1_targets.tsv"
    shell:
        "Rscript scripts/R/13_prioritize_targets.R"

rule report:
    input:
        "results/prioritization/target_shortlist.tsv"
    output:
        "results/reports/final_report.html"
    shell:
        "Rscript scripts/R/14_make_report.R"
