# Metadata

Place sample metadata tables here.

Expected naming:

- `GSE104415_metadata.tsv`
- `GSE163523_metadata.tsv`
- `GSE239687_metadata.tsv`
- `GSM7734401_metadata.tsv`

Required columns:

```text
sample_id    dataset_id    group    condition
```

Recommended optional columns:

```text
batch    sex    age    tissue    platform    species    tert_status
```

The `sample_id` values must exactly match the expression matrix column names.

