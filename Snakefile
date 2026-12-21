import csv
import os
import shutil

configfile: "config/config.yaml"

RSCRIPT = None
if os.name == "nt":
    windows_rscript = r"C:\Program Files\R\R-4.6.2\bin\x64\Rscript.exe"
    if os.path.exists(windows_rscript):
        RSCRIPT = windows_rscript
if RSCRIPT is None:
    RSCRIPT = os.environ.get("RSCRIPT") or shutil.which("Rscript")
if RSCRIPT is None:
    raise Exception("Rscript not found; configure R-4.6.2 or add Rscript to PATH")


def read_tsv(path):
    with open(path, newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


TX_DATASETS = read_tsv(config["transcriptomics"]["config"])
TX_INPUTS = sorted({
    path
    for row in TX_DATASETS
    for path in (row["expression_file"], row["metadata_file"])
})
EPI_DATASETS = read_tsv(config["epigenomics"]["config"])
EPI_INPUTS = [row["file"] for row in EPI_DATASETS]
TX_PCA = [f"results/transcriptomics/qc/{row['dataset_id']}_PCA.png" for row in TX_DATASETS]


rule all:
    input:
        "results/transcriptomics/differential_expression/all_DE.tsv",
        "results/transcriptomics/enrichment/all_fgsea.tsv",
        "results/transcriptomics/meta_analysis/telomere_meta.tsv",
        "results/transcriptomics/signature/telomere_signature.tsv",
        "results/transcriptomics/signature/telomere_aging_index.tsv",
        "results/transcriptomics/signature/tert_target_score.tsv",
        "results/transcriptomics/figures/DE_volcano.png",
        TX_PCA,
        "results/epigenomics/qc/GSE93957_QC.tsv",
        "results/epigenomics/qc/GSE93957_PCA.png",
        "results/epigenomics/DMP/all_DMP.tsv",
        "results/epigenomics/DMR/annotated_DMP_gene_mapping.tsv",
        "results/epigenomics/age/GSE93957_epigenetic_age.tsv",
        "results/epigenomics/figures/epigenetic_age.png",
        "results/integration/exploratory_cross_study_gene_overlap.tsv",
        "results/integration/figures/exploratory_cross_study_gene_overlap.png"


rule setup:
    input:
        "R/00_setup.R"
    output:
        touch("data/.initialized")
    shell:
        '"{RSCRIPT}" R/00_setup.R'


rule transcriptomic_qc:
    input:
        initialized="data/.initialized",
        files=TX_INPUTS,
        config=config["transcriptomics"]["config"],
        script="R/transcriptomics/01_qc_normalization.R"
    output:
        normalized="data/processed/transcriptomics/normalized_datasets.rds",
        pca=TX_PCA
    shell:
        '"{RSCRIPT}" R/transcriptomics/01_qc_normalization.R'


rule transcriptomic_de:
    input:
        normalized="data/processed/transcriptomics/normalized_datasets.rds",
        contrasts=config["transcriptomics"]["contrasts"],
        script="R/transcriptomics/02_differential_expression.R"
    output:
        "results/transcriptomics/differential_expression/all_DE.tsv"
    shell:
        '"{RSCRIPT}" R/transcriptomics/02_differential_expression.R'


rule transcriptomic_enrichment:
    input:
        de="results/transcriptomics/differential_expression/all_DE.tsv",
        gene_sets=config["gene_sets"]["config"],
        script="R/transcriptomics/03_enrichment.R"
    output:
        "results/transcriptomics/enrichment/all_fgsea.tsv"
    shell:
        '"{RSCRIPT}" R/transcriptomics/03_enrichment.R'


rule transcriptomic_consensus:
    input:
        de="results/transcriptomics/differential_expression/all_DE.tsv",
        enrichment="results/transcriptomics/enrichment/all_fgsea.tsv",
        config=config["transcriptomics"]["config"],
        script="R/transcriptomics/04_meta_analysis.R"
    output:
        "results/transcriptomics/meta_analysis/telomere_meta.tsv"
    shell:
        '"{RSCRIPT}" R/transcriptomics/04_meta_analysis.R'


rule transcriptomic_signature:
    input:
        meta="results/transcriptomics/meta_analysis/telomere_meta.tsv",
        script="R/transcriptomics/05_telomere_signature.R"
    output:
        "results/transcriptomics/signature/telomere_signature.tsv"
    shell:
        '"{RSCRIPT}" R/transcriptomics/05_telomere_signature.R'


rule telomere_aging_index:
    input:
        signature="results/transcriptomics/signature/telomere_signature.tsv",
        normalized="data/processed/transcriptomics/normalized_datasets.rds",
        script="R/transcriptomics/06_external_signatures.R"
    output:
        "results/transcriptomics/signature/telomere_aging_index.tsv"
    shell:
        '"{RSCRIPT}" R/transcriptomics/06_external_signatures.R'


rule tert_target_score:
    input:
        signature="results/transcriptomics/signature/telomere_signature.tsv",
        normalized="data/processed/transcriptomics/normalized_datasets.rds",
        gene_sets=config["gene_sets"]["config"],
        script="R/transcriptomics/07_telomere_aging_index.R"
    output:
        "results/transcriptomics/signature/tert_target_score.tsv"
    shell:
        '"{RSCRIPT}" R/transcriptomics/07_telomere_aging_index.R'


rule transcriptomic_visualization:
    input:
        tai="results/transcriptomics/signature/telomere_aging_index.tsv",
        de="results/transcriptomics/differential_expression/all_DE.tsv",
        script="R/transcriptomics/08_visualization.R"
    output:
        "results/transcriptomics/figures/DE_volcano.png"
    shell:
        '"{RSCRIPT}" R/transcriptomics/08_visualization.R'


rule epigenomic_qc:
    input:
        initialized="data/.initialized",
        matrices=EPI_INPUTS,
        config=config["epigenomics"]["config"],
        samples=config["epigenomics"]["samples"],
        script="R/epigenomics/01_epigenomic_qc.R"
    output:
        qc="results/epigenomics/qc/GSE93957_QC.tsv",
        pca="results/epigenomics/qc/GSE93957_PCA.png"
    shell:
        '"{RSCRIPT}" R/epigenomics/01_epigenomic_qc.R'


rule differential_methylation:
    input:
        qc="results/epigenomics/qc/GSE93957_QC.tsv",
        contrasts=config["epigenomics"]["contrasts"],
        samples=config["epigenomics"]["samples"],
        script="R/epigenomics/02_differential_methylation.R"
    output:
        "results/epigenomics/DMP/all_DMP.tsv"
    shell:
        '"{RSCRIPT}" R/epigenomics/02_differential_methylation.R'


rule regulatory_annotation:
    input:
        dmp="results/epigenomics/DMP/all_DMP.tsv",
        annotation="data/gene_sets/mm10_cpg_annotation.tsv",
        script="R/epigenomics/03_regulatory_enrichment.R"
    output:
        mapping="results/epigenomics/DMR/annotated_DMP_gene_mapping.tsv",
        promoter="results/epigenomics/DMR/promoter_DMP_gene_mapping.tsv"
    shell:
        '"{RSCRIPT}" R/epigenomics/03_regulatory_enrichment.R'


rule epigenetic_age_proxy:
    input:
        beta=EPI_INPUTS,
        samples=config["epigenomics"]["samples"],
        script="R/epigenomics/04_epigenetic_age.R"
    output:
        "results/epigenomics/age/GSE93957_epigenetic_age.tsv"
    shell:
        '"{RSCRIPT}" R/epigenomics/04_epigenetic_age.R'


rule epigenomic_visualization:
    input:
        qc="results/epigenomics/qc/GSE93957_QC.tsv",
        dmp="results/epigenomics/DMP/all_DMP.tsv",
        age="results/epigenomics/age/GSE93957_epigenetic_age.tsv",
        promoter="results/epigenomics/DMR/promoter_DMP_gene_mapping.tsv",
        script="R/epigenomics/05_epigenomic_visualization.R"
    output:
        "results/epigenomics/figures/epigenetic_age.png"
    shell:
        '"{RSCRIPT}" R/epigenomics/05_epigenomic_visualization.R'


rule summarize_exploratory_cross_study_overlap:
    input:
        signature="results/transcriptomics/signature/telomere_signature.tsv",
        promoter="results/epigenomics/DMR/promoter_DMP_gene_mapping.tsv",
        script="R/integration/01_exploratory_cross_study_overlap.R"
    output:
        "results/integration/exploratory_cross_study_gene_overlap.tsv"
    shell:
        '"{RSCRIPT}" R/integration/01_exploratory_cross_study_overlap.R'


rule visualize_exploratory_cross_study_overlap:
    input:
        overlap="results/integration/exploratory_cross_study_gene_overlap.tsv",
        script="R/integration/02_exploratory_cross_study_overlap_visualization.R"
    output:
        "results/integration/figures/exploratory_cross_study_gene_overlap.png"
    shell:
        '"{RSCRIPT}" R/integration/02_exploratory_cross_study_overlap_visualization.R'
