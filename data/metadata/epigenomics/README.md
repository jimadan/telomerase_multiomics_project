## Metadata requirements

Each omics modality requires a metadata table.

### Transcriptomics

Required columns:

- sample_id
- condition
- dataset_id

Recommended:

- tissue
- cell_type
- sex
- batch
- age
- genotype
- tert_status


### Epigenomics

Required columns:

- sample_id
- dataset_id
- age
- tissue
- group

Recommended:

- sex
- genotype
- batch
- strain