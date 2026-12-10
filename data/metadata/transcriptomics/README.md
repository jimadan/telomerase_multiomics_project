# Transcriptomic sample metadata

This directory contains sample metadata for the active bulk transcriptomic studies. The expression matrix column names and metadata `sample_id` values must match exactly. The configured dataset and contrast tables are in `config/`.

Include one row per assayed biological sample and record known condition, age, tissue/region, genotype, treatment, sex, platform, batch, and source accession. Preserve unknown values as unknown rather than deriving them without evidence. Document sample exclusions and keep metadata consistent with the final matrix.

GSE172410 pseudobulk metadata is stored beside the pseudobulk count matrix at `data/raw/transcriptomics/GSE172410_Aging_Muscle/pseudobulk_metadata.tsv`. It includes three samples assigned to each age group and a mixed mononuclear label. Verify biological independence from the source study metadata before interpreting these as independent biological replicates.
