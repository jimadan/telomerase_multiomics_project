# Dataset requirements

This repository currently analyzes mouse transcriptomic and DNA-methylation studies. New datasets should be added only with a documented biological design, usable sample metadata, and a method appropriate to the assay.

## Required dataset documentation

For every dataset, record:

- GEO accession and source file provenance
- species, tissue or cell population, assay, and platform
- sample identifier and condition for every matrix column
- biological replicate definition and sample independence evidence
- gene/CpG identifier type and genome/build or annotation where relevant
- preprocessing already applied by the source study
- planned contrasts and any covariates

## Expression matrix and metadata

Expression matrices should have features in rows and samples in columns. Preserve raw counts when available and record whether a matrix contains counts, normalized abundance, or log expression. Do not mix scales or assays in one differential model.

At minimum, metadata must provide `sample_id`, `dataset_id`, and `condition`, with `sample_id` matching matrix column names exactly. Include tissue/region, age, sex, genotype, treatment, batch, and platform when known. Use an explicit unknown/missing value rather than inferring metadata from an identifier.

For single-cell data, retain cell-level matrices for QC and annotation. For condition-level inference, aggregate counts by biological sample and cell type only after cell types are defensibly annotated. Do not treat cells as independent biological replicates. The current GSE172410 pseudobulk represents mixed mononuclear cells, so it cannot support cell-type-specific inference without annotation and re-aggregation.

## DNA methylation

Record whether the input consists of beta values, methylation proportions, or sequencing coverage, along with filtering, normalization, genome build, CpG annotation, and coverage thresholds. Sample metadata must identify sample, dataset, condition/age, and tissue. Fit contrasts within comparable tissues and account for design variables when metadata and replication permit.

## Cross-study comparisons

Analyze each study in its own design first. Cross-study comparisons require compatible species, identifiers, direction conventions, and clearly defined gene universes. Overlap between separate cohorts is exploratory and does not confirm a shared pattern. Confirmatory cross-omics claims require a prespecified statistical test and independent validation; sample-matched designs are needed for paired sample-level integration.

## Current configured studies

- Transcriptomics: GSE104415, GSE163523, GSE241725, and GSE172410.
- DNA methylation: GSE93957.

The active contrasts are the source of truth in `config/transcriptomics_contrasts.tsv` and `config/epigenomics_contrasts.tsv`. Update these tables and the associated sample metadata together when the inputs or design change.
