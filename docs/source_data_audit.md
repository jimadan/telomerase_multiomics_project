# Source data inventory and audit

This inventory reflects the active project configuration and repository inputs. Dataset design and contrasts are defined in `config/transcriptomics.tsv`, `config/transcriptomics_contrasts.tsv`, `config/epigenomics.tsv`, and `config/epigenomics_contrasts.tsv`. Local files should be checked against the GEO series and sample records before publication.

## Active transcriptomic studies

| Study | Local input | Design and configured comparison | Audit note |
|---|---|---|---|
| GSE104415 | `data/raw/transcriptomics/GSE104415_expression.tsv` | TERT-high vs TERT-low mouse hepatocytes | Confirm matrix scale/count status and sample names against metadata. |
| GSE163523 | `data/raw/transcriptomics/GSE163523/` plus configured expression matrix | TAM vs CTL in cortical and hippocampal neurons | Per-sample count files are present; confirm the merged matrix and gene identifiers align with metadata. |
| GSE241725 | `data/raw/transcriptomics/GSE241725_expression.tsv` | KO vs WT in DSS-treated colon | The current matrix and metadata retain DSS-treated groups only; the configured contrast is KO_DSS vs WT_DSS. |
| GSE172410 | `data/raw/transcriptomics/scRNA/GSE172410/` and `data/raw/transcriptomics/GSE172410_Aging_Muscle/` | Six-month Young vs 24-month Old skeletal muscle | Six GSM matrices are retained, with three assigned to each age. Pseudobulk is labeled `Mononuclear_mixed`; no resolved cell-type labels are available in the local annotation. Confirm animal-level replication in the GEO metadata before interpreting biological replication. |

## Active methylation study

| Study | Local input | Configured comparison | Audit note |
|---|---|---|---|
| GSE93957 | `data/raw/epigenomics/methylation/GSE93957_RAW/GSE93957_beta_matrix.tsv.gz` and per-sample coverage files | 41-week vs 1-week, separately in cortex, heart, liver, and lung | The metadata includes multiple ages, but the configured DMP contrasts use only 41wk and 1wk. Review the current PCA and QC outputs and verify beta-matrix sample mapping. |

## Metadata and replication

Sample metadata are stored under `data/metadata/` and `config/epigenomics_samples.tsv`; the GSE172410 pseudobulk metadata is alongside its count matrix. Before inference, compare all sample IDs with the relevant matrix columns, verify exclusions, and consult GEO/sample-level source records for animal identity, pooling, and independence. A GEO GSM is a submitted sample identifier and should not by itself be taken as proof of an independent biological replicate.

## Interpretation limits

- These are independent studies with different tissues, interventions, ages, and assays. Analyze within study and treat between-study overlap as exploratory.
- GSE172410 is mixed-cell pseudobulk at present; observed differences may include cell-composition changes and within-cell expression changes.
- The GSE93957 fallback methylation score is not a validated epigenetic clock unless a validated clock definition and scoring method are supplied.
- Custom gene sets must be checked for mouse/human compatibility and identifier mapping before enrichment or overlap analysis.
