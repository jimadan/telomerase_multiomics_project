# Epigenomic sample metadata

Sample metadata for the active methylation study are configured in `config/epigenomics_samples.tsv`; the per-study metadata file is `GSE93957_metadata.tsv`.

Keep one row per sample and match IDs exactly to the beta matrix columns. Required interpretation fields include age/condition and organ/tissue; add animal identifier, sex, genotype, and batch when available from source records. GSE93957 includes multiple ages, while the active differential methylation contrasts compare 41-week with 1-week samples by tissue. Confirm sample mapping and biological replication from the original study records.
