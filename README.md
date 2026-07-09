# Telomerase Multi-Omics Integration Project

Working title:

**Multi-omics integration of telomerase perturbation models reveals conserved transcriptomic signatures of aging and metabolic regulation**

This project is a reproducible bioinformatics workflow for integrating telomerase activation and telomerase loss-of-function models across public or user-provided datasets. It is designed so that raw expression matrices and sample metadata can be added later without changing the core pipeline.

## Biological Design

### Group 1: Telomerase-active / longevity-like models

- `GSE104415`
- `GSE163523`

Expected signature: **rejuvenation / telomerase activation**

### Group 2: Telomerase knockout / aging-like models

- `GSE239687`
- `GSM7734401`

Expected signature: **senescence / telomerase loss**

### Group 3: Functional gene sets

- MSigDB TERT targets
- p53 pathway
- mTOR pathway
- inflammation
- aging and senescence pathways
- metabolism and mitochondrial regulation
- cancer-related pathways

## Main Outputs

1. Dataset-level quality control
2. Normalization
3. Differential expression analysis
   - KO vs WT
   - TERT-high vs TERT-low
   - telomerase-active vs control
4. Batch correction and integration
   - `limma::removeBatchEffect`
   - optional `sva::ComBat`
5. Meta-analysis across datasets
6. Gene set enrichment analysis
7. Conserved telomerase perturbation signature
8. Telomere Aging Index score

## Folder Structure

```text
telomerase_multiomics_project/
  config/
    datasets.tsv
    contrasts.tsv
    gene_sets.tsv
  data/
    raw/
    metadata/
    processed/
    gene_sets/
  docs/
    dataset_requirements.md
    methods_template.md
  notebooks/
  R/
    00_setup.R
    01_qc_normalization.R
    02_differential_expression.R
    03_batch_integration.R
    04_meta_analysis.R
    05_enrichment.R
    06_telomere_aging_index.R
    utils.R
  results/
    qc/
    differential_expression/
    integration/
    enrichment/
    signature/
  scripts/
    run_pipeline.R
```

## Input Format

Each dataset should have:

- an expression matrix in `data/raw/`
- a metadata table in `data/metadata/`
- one row in `config/datasets.tsv`
- one or more contrasts in `config/contrasts.tsv`

Expression matrices should use genes as rows and samples as columns.

Metadata must include at least:

- `sample_id`
- `condition`
- `dataset_id`
- `group`

Optional useful columns:

- `batch`
- `sex`
- `age`
- `tissue`
- `platform`
- `species`
- `tert_status`

## Quick Start

Install R packages:

```r
install.packages(c(
  "tidyverse",
  "data.table",
  "pheatmap",
  "ggrepel",
  "matrixStats",
  "BiocManager"
))

BiocManager::install(c(
  "limma",
  "edgeR",
  "DESeq2",
  "sva",
  "clusterProfiler",
  "org.Hs.eg.db",
  "org.Mm.eg.db",
  "fgsea",
  "msigdbr"
))
```

Run the pipeline from this folder:

```r
source("scripts/run_pipeline.R")
```

## Notes

- RNA-seq count matrices are analyzed with `DESeq2`.
- Microarray or already-normalized expression matrices are analyzed with `limma`.
- Cross-dataset integration is performed on normalized log-scale expression.
- The Telomere Aging Index is computed from conserved senescence-up and rejuvenation-up genes.


Initial project template generated with the assistance of AI coding tools.