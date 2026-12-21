# Telomerase, aging, and omics in mouse datasets

This project explores how telomerase perturbation and aging relate to gene expression and DNA methylation in mouse datasets. The sections below introduce the scientific question, study data, analysis workflow, and limits of the current conclusions.

## Project question

Do transcriptomic patterns observed in TERT perturbation and aging studies overlap with age-associated DNA methylation patterns?

The project analyzes each study within its own design, then presents gene-level overlap across separate studies as a hypothesis-generating comparison. The RNA and methylation datasets are not matched at the sample or cohort level. Their overlap has not been evaluated with a formal enrichment test or independently validated, so the current analyses do **not** establish a confirmed shared biological signature, coordinated regulation, or causality.

## Datasets

| Assay | GEO study | Biological context | Configured comparison |
|---|---|---|---|
| Bulk RNA-seq | [GSE104415](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104415) | Mouse hepatocytes | TERT-high vs TERT-low |
| Bulk RNA-seq | [GSE163523](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE163523) | Inducible TERT activation in cortical and hippocampal neurons | TAM vs CTL, by region |
| Bulk RNA-seq | [GSE241725](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE241725) | TERT perturbation in DSS-treated mouse colon | KO vs WT, DSS-treated samples |
| scRNA-seq pseudobulk | [GSE172410](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE172410) | Mouse skeletal muscle, 6-month and 24-month groups | Old vs Young |
| Whole-genome bisulfite sequencing | [GSE93957](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE93957) | Mouse cortex, heart, liver, and lung across age groups | 41-week vs 1-week, by tissue |

Dataset paths, sample annotations, and contrasts are configured under [`config/`](config/). The GSE172410 pseudobulk uses a mixed mononuclear-cell label (`Mononuclear_mixed`), not resolved cell types. Sample independence should be checked against the original GEO and study metadata. See the [source data audit](docs/source_data_audit.md).

## Analysis workflow

The Snakemake workflow and R scripts perform:

- Per-study expression QC, normalization, PCA, and differential expression
- Gene-set enrichment and an exploratory directional summary across selected transcriptomic studies
- Methylation QC/PCA and tissue-specific differential methylation
- CpG-to-gene annotation and an exploratory transcriptome–methylation candidate overlap
- Exploratory expression and methylation score visualizations

The cross-study overlap is summarized in `results/integration/exploratory_cross_study_gene_overlap.tsv` and visualized in `results/integration/figures/exploratory_cross_study_gene_overlap.png` after running the workflow. The TAI score is an exploratory expression score, not a validated biomarker. The methylation score is a variable-CpG summary, not a validated epigenetic clock.

## Running the project

Run commands from the repository root. You need R with the packages used by the scripts and Snakemake available in your environment. On Windows, the workflow prefers `C:\Program Files\R\R-4.6.2\bin\x64\Rscript.exe` when present; otherwise it uses `Rscript` from `PATH`. Set the `RSCRIPT` environment variable to choose a specific installation when the Windows 4.6.2 path is not present.

```bash
snakemake --cores 4
```

A sequential R entry point is also available:

```r
source("scripts/run_pipeline.R")
```

Raw study matrices are not distributed by this repository. Obtain the source data from GEO, place files at the paths specified in `config/`, and check the sample metadata before running. The workflow checks configured file paths and sample matching; review model assumptions and per-study QC before interpreting results. Package versions are not yet pinned in a lockfile.

## Repository guide

- [`Snakefile`](Snakefile): workflow rules and output targets
- [`config/`](config/): datasets, sample metadata, contrasts, and gene sets
- [`R/`](R/): analysis and visualization code
- [`scripts/`](scripts/): data preparation and workflow entry points
- [`notebooks/Exploratory_Cross_Study_Report.ipynb`](notebooks/Exploratory_Cross_Study_Report.ipynb): read-only viewer for generated outputs
- [`docs/methods_template.md`](docs/methods_template.md): methods reporting template
- [`docs/integration_status.md`](docs/integration_status.md): evidence limits and follow-up requirements
- [`docs/dataset_requirements.md`](docs/dataset_requirements.md): requirements for adding datasets

## Interpretation and limitations

- These studies differ in tissue, intervention, age, assay, and sample processing. Interpret results within each study before comparing candidate genes.
- GSE172410 mixed-cell pseudobulk can reflect both cell-composition changes and expression changes within cell types; resolved cell-type interpretation is not supported by the current annotation.
- The configured GSE93957 differential contrasts use only 1-week and 41-week samples, despite additional ages in the study.
- The cross-study gene overlap is unpaired, descriptive, not formally tested, and not independently validated.
- PCA separation and exploratory scores are descriptive. Neither alone establishes a robust biological effect.

## AI assistance

AI tools assisted with code editing, documentation, and troubleshooting. The project authors remain responsible for reviewing the implementation, checking results, and interpreting the analyses. AI assistance is not independent scientific validation.

## Reuse

Cite the original GEO studies when presenting or reusing their data, and report the input files, sample handling, contrasts, software versions, and model used. The software in this repository is licensed under the [MIT License](LICENSE). This license does not apply to third-party datasets or other materials with separate terms.
