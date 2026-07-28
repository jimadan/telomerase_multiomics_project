import os,shutil

configfile:"config/config.yaml"

RSCRIPT=shutil.which("Rscript")
if RSCRIPT is None:
    for p in [r"C:\Program Files\R\R-4.6.1\bin\Rscript.exe",r"C:\Program Files\R\R-4.6.1\bin\x64\Rscript.exe"]:
        if os.path.exists(p):
            RSCRIPT=p
            break
if RSCRIPT is None:
    raise Exception("Rscript not found")

print("Using Rscript:",RSCRIPT)

rule all:
    input:
        "results/transcriptomics/differential_expression/all_DE.tsv",
        "results/transcriptomics/enrichment/all_fgsea.tsv",
        "results/transcriptomics/signature/telomere_signature.tsv",
        "results/transcriptomics/signature/tert_target_score.tsv",
        "results/epigenomics/qc/GSE93957_QC.tsv",
        "results/epigenomics/DMP/all_DMP.tsv",
        "results/epigenomics/DMR/annotated_DMP_gene_mapping.tsv",
        "results/epigenomics/age/GSE93957_epigenetic_age.tsv",
        "results/integration/integrated_telomere_signature.tsv"

rule setup:
    output:
        touch("data/.initialized")
    shell:
        '"{RSCRIPT}" R/00_setup.R'

rule transcriptomic_qc:
    input:"data/.initialized"
    output:"data/processed/transcriptomics/normalized_datasets.rds"
    shell:
        '"{RSCRIPT}" R/transcriptomics/01_qc_normalization.R'

rule transcriptomic_de:
    input:"data/processed/transcriptomics/normalized_datasets.rds"
    output:"results/transcriptomics/differential_expression/all_DE.tsv"
    shell:
        '"{RSCRIPT}" R/transcriptomics/02_differential_expression.R'

rule transcriptomic_enrichment:
    input:"results/transcriptomics/differential_expression/all_DE.tsv"
    output:"results/transcriptomics/enrichment/all_fgsea.tsv"
    shell:
        '"{RSCRIPT}" R/transcriptomics/03_enrichment.R'

rule transcriptomic_meta:
    input:"results/transcriptomics/enrichment/all_fgsea.tsv"
    output:"results/transcriptomics/signature/telomere_signature.tsv"
    shell:
        '"{RSCRIPT}" R/transcriptomics/05_telomere_signature.R'

rule telomere_index:
    input:
        "results/transcriptomics/signature/telomere_signature.tsv"
    output:
        "results/transcriptomics/signature/tert_target_score.tsv"
    shell:
        '"{R}" R/transcriptomics/07_telomere_aging_index.R'

rule epigenomic_qc:
    input:"data/.initialized"
    output:"results/epigenomics/qc/GSE93957_QC.tsv"
    shell:
        '"{RSCRIPT}" R/epigenomics/01_epigenomic_qc.R'

rule differential_methylation:
    input:"results/epigenomics/qc/GSE93957_QC.tsv"
    output:"results/epigenomics/DMP/all_DMP.tsv"
    shell:
        '"{RSCRIPT}" R/epigenomics/02_differential_methylation.R'

rule regulatory_annotation:
    input:"results/epigenomics/DMP/all_DMP.tsv"
    output:"results/epigenomics/DMR/annotated_DMP_gene_mapping.tsv"
    shell:
        '"{RSCRIPT}" R/epigenomics/03_regulatory_enrichment.R'

rule epigenetic_age:
    input:"results/epigenomics/DMR/annotated_DMP_gene_mapping.tsv"
    output:"results/epigenomics/age/GSE93957_epigenetic_age.tsv"
    shell:
        '"{RSCRIPT}" R/epigenomics/04_epigenetic_age.R'

rule integrate_multiomics:
    input:
        signature="results/transcriptomics/signature/telomere_signature.tsv",
        age="results/epigenomics/age/GSE93957_epigenetic_age.tsv"
    output:
        "results/integration/integrated_telomere_signature.tsv"
    shell:
        '"{R}" R/integration/01_integrate_signatures.R'