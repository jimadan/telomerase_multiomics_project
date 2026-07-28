# Telomerase Multi-Omics Integration Project

**Working title**

**Multi-omics integration of transcriptomic and epigenomic telomerase perturbation models reveals conserved signatures of aging, metabolic regulation and epigenetic remodeling**

---

## Overview

This project is a fully reproducible **Snakemake + R** workflow for integrating transcriptomic and epigenomic datasets that investigate telomerase activation, telomerase deficiency and aging-related phenotypes.

The pipeline supports multiple independent studies and performs standardized preprocessing, differential analysis, meta-analysis, functional enrichment, epigenomic characterization and multi-omics integration.

New datasets can be incorporated simply by adding the corresponding metadata and updating the configuration tables, without modifying the analysis code.

---

# Biological Design

## Transcriptomic datasets

The workflow integrates multiple transcriptomic studies representing different biological contexts of telomerase perturbation.

### Telomerase activation / rejuvenation models

* **GSE104415**
* **GSE163523**

Expected biological signature:

* enhanced telomerase activity
* reduced aging-associated expression
* metabolic remodeling
* neuroprotective pathways

### Telomerase loss-of-function / aging models

* **GSE241725**
* Gao endothelial TERT knockout pseudobulk scRNA-seq

Expected biological signature:

* senescence
* inflammatory activation
* impaired mitochondrial function
* aging-associated transcriptional programs

---

## Epigenomic datasets

Current implementation includes whole-genome DNA methylation analysis.

### DNA methylation

* **GSE93957**

The workflow performs:

* methylation quality control
* normalization
* differential methylation analysis
* promoter annotation
* regulatory enrichment
* epigenetic age estimation

---

## Functional gene sets

Gene sets may originate from:

* MSigDB collections
* custom GMT files
* TERT target genes
* senescence signatures
* inflammatory pathways
* mitochondrial pathways
* metabolic pathways
* p53 signaling
* mTOR signaling
* additional user-defined collections

Configuration is handled through:

```
config/gene_sets.tsv
```

---

# Pipeline Modules

## Transcriptomics

1. Quality control
2. Expression normalization
3. Differential expression analysis
4. Functional enrichment (FGSEA)
5. Cross-study meta-analysis
6. Conserved telomerase signature generation
7. TERT target scoring
8. Telomere Aging Index (TAI)
9. Visualization

---

## Epigenomics

1. Methylation quality control
2. Beta-value normalization
3. Differentially methylated probe (DMP) analysis
4. CpG annotation
5. Promoter enrichment
6. Epigenetic age estimation
7. Visualization

---

## Multi-omics Integration

The integration module combines transcriptomic and epigenomic results to identify genes showing coordinated transcriptional and epigenetic regulation.

Current outputs include:

* integrated telomerase signature
* transcriptome–epigenome overlap
* integrated visualizations

---

# Main Outputs

## Transcriptomics

* sample QC
* PCA plots
* normalized expression matrices
* differential expression tables
* pathway enrichment
* meta-analysis
* conserved telomerase signature
* TERT target score
* Telomere Aging Index (TAI)

---

## Epigenomics

* methylation QC
* PCA
* differential methylation
* annotated DMP tables
* promoter enrichment
* epigenetic age estimates
* methylation visualizations

---

## Integration

* integrated transcriptomic–epigenomic signature
* overlap tables
* multi-omics figures

---

# Project Structure

```text
telomerase_multiomics_project/

├── config/
│   ├── transcriptomics.tsv
│   ├── transcriptomics_contrasts.tsv
│   ├── epigenomics.tsv
│   ├── epigenomics_contrasts.tsv
│   ├── epigenomics_samples.tsv
│   └── gene_sets.tsv
│
├── data/
│   ├── raw/
│   ├── metadata/
│   ├── processed/
│   │   ├── transcriptomics/
│   │   ├── epigenomics/
│   │   └── integrated/
│   └── gene_sets/
│
├── R/
│   ├── utils.R
│   ├── 00_setup.R
│   ├── transcriptomics/
│   ├── epigenomics/
│   └── integration/
│
├── results/
│   ├── transcriptomics/
│   ├── epigenomics/
│   ├── integration/
│   └── multiomics/
│
├── scripts/
│   ├── run_pipeline.R
│   ├── 00_wgbs_import.R
│   ├── 00b_process_scRNA.R
│   └── import_GSE163523.R
│
├── notebooks/
│
├── docs/
│
├── Snakefile
│
└── README.md
```

---

# Configuration

## Transcriptomic datasets

Each dataset requires one row in:

```
config/transcriptomics.tsv
```

and one or more contrasts in:

```
config/transcriptomics_contrasts.tsv
```

---

## Epigenomic datasets

Each methylation dataset requires one row in:

```
config/epigenomics.tsv
```

plus sample metadata:

```
config/epigenomics_samples.tsv
```

and one or more contrasts:

```
config/epigenomics_contrasts.tsv
```

---

# Input Requirements

## Transcriptomics

Expression matrix

* genes as rows
* samples as columns

Metadata must contain at least:

* sample_id
* dataset_id
* condition

Optional columns include:

* batch
* tissue
* age
* sex
* platform
* species
* treatment
* genotype

---

## Epigenomics

Supported inputs include:

* beta-value matrices
* array methylation matrices
* whole-genome bisulfite sequencing-derived beta matrices

Sample metadata should include:

* sample_id
* dataset_id
* condition

---

# Main Software

## CRAN

* tidyverse
* data.table
* matrixStats
* ggplot2
* pheatmap
* ggrepel
* viridis

## Bioconductor

* limma
* DESeq2
* fgsea
* msigdbr
* AnnotationDbi
* org.Mm.eg.db

Additional packages may be required depending on the selected datasets.

---

# Running the Pipeline

Execute the complete workflow using Snakemake:

```bash
snakemake --cores <N>
```

or execute the R workflow directly:

```r
source("scripts/run_pipeline.R")
```

---

# Current Outputs

The workflow generates:

* quality-control reports
* PCA plots
* differential expression results
* differential methylation results
* pathway enrichment
* meta-analysis
* telomerase gene signatures
* Telomere Aging Index scores
* TERT target scores
* promoter enrichment
* epigenetic age estimates
* integrated transcriptomic–epigenomic signatures
* publication-ready figures

---

# Reproducibility

The project is designed to be reproducible through:

* Snakemake workflow management
* configuration-driven analyses
* standardized input tables
* deterministic R scripts
* version-controlled outputs

---

# Future Extensions

Planned developments include:

* ATAC-seq integration
* ChIP-seq integration
* chromatin accessibility analyses
* network analysis
* cross-species orthology mapping
* additional epigenetic clocks
* single-cell multi-omics integration
* automated report generation

---

# Citation

If you use this workflow in a publication, please cite the original datasets together with the software packages employed in the analysis.

---

*Initial project template generated with AI-assisted coding tools and subsequently expanded into a modular transcriptomic–epigenomic multi-omics analysis framework.*
