# Dataset Requirements

For each telomerase dataset, provide:

1. Expression matrix
2. Sample metadata
3. Clear biological contrast
4. Assay type
5. Species and gene identifier type

## Expression Matrix

Genes must be rows and samples must be columns.

Accepted data types:

- raw RNA-seq counts
- normalized RNA-seq expression
- microarray log-expression
- proteomics abundance matrix
- methylation or other omics matrix, if feature identifiers are consistent

## Metadata

Minimum columns:

```text
sample_id
dataset_id
group
condition
```

Recommended columns:

```text
batch
sex
age
tissue
platform
species
tert_status
```

## Conditions

Use consistent labels where possible:

- `WT`
- `TERT_KO`
- `control`
- `TERT_active`
- `TERT_high`
- `TERT_low`

