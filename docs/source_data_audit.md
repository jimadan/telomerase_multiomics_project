# Source Data Audit

Checked local source folder:

```text
D:\Downloads\Telomerasa project
```

## Useful Files

### GSE104415: hepatocytes with TERT-high vs TERT-low

Status: directly usable as bulk RNA-seq counts.

Useful files:

- `Hepatocitos con TERT alto vs bajo (RNA-seq)\GSE104415_counts.csv\GSE104415_counts.csv`
- `Hepatocitos con TERT alto vs bajo (RNA-seq)\GSE104415_series_matrix.txt\GSE104415_series_matrix.txt`

Count matrix columns:

- `Tert_pos_1`
- `Tert_pos_2`
- `Tert_pos_3`
- `Tert_neg_1`
- `Tert_neg_2`
- `Tert_neg_3`

Recommended contrast:

- `TERT_high` vs `TERT_low`

Notes:

- Mouse hepatocytes.
- Series metadata confirms tert status as `TERT(High) cells` and `TERT(Low) cells`.
- The count file has both numeric gene IDs and gene symbols; gene symbols are in the `ID` column.

### GSE163523: neurons with TERT activation

Status: useful, but needs preprocessing before the main bulk pipeline.

Useful files:

- `Neuronas con activación de TERT (aging brain)\GSE163523_RAW\*.htseqcount.gene.annotated.tsv.gz`
- `Neuronas con activación de TERT (aging brain)\GSE163523_series_matrix.txt\GSE163523_series_matrix.txt`

Raw files:

- 16 per-sample HTSeq count files.
- Columns include `gene_id`, `count`, `gene_name`, and annotation fields.

Sample groups:

- cortical neurons, control
- cortical neurons, treated
- hippocampal neurons, control
- hippocampal neurons, treated

Recommended contrasts:

- cortical neurons: treated vs control
- hippocampal neurons: treated vs control
- optional combined model with tissue as covariate

Notes:

- Mouse.
- Needs a merge step to build one gene-by-sample count matrix.
- Use `gene_name` or Ensembl `gene_id` consistently.

### GSE241725: colon TERT knockout / inflammation model

Status: directly usable as bulk RNA-seq counts.

Useful files:

- `RNA-seq TERT knockout en tejido (colon)\GSE241725_raw_counts.tsv\GSE241725_raw_counts.tsv`
- `RNA-seq TERT knockout en tejido (colon)\GSE241725_series_matrix.txt\GSE241725_series_matrix.txt`

Count matrix columns:

- `WT_UT_rep1`, `WT_UT_rep2`
- `KO_UT_rep1`, `KO_UT_rep2`
- `VAA_UT_rep1`, `VAA_UT_rep2`
- `WT_DSS_rep1`, `WT_DSS_rep2`, `WT_DSS_rep3`
- `VAA_DSS_rep1`, `VAA_DSS_rep2`, `VAA_DSS_rep3`
- `KO_DSS_rep1`, `KO_DSS_rep2`, `KO_DSS_rep3`

Recommended contrasts:

- `KO_UT` vs `WT_UT`
- `KO_DSS` vs `WT_DSS`
- optional `VAA_UT` vs `WT_UT`
- optional `VAA_DSS` vs `WT_DSS`

Notes:

- `GSM7734401` is one sample inside this series, not the best dataset-level identifier.
- Use `GSE241725` as the dataset ID in the project.

### GSE239687: endothelial TERT knockout, single-cell RNA-seq

Status: useful, but not directly compatible with the current bulk RNA-seq pipeline.

Useful files:

- `TERT knockout endotelial (bulk + single-cell RNA-seq) (Important)\GSE239687_RAW\*_matrix.mtx.gz`
- `TERT knockout endotelial (bulk + single-cell RNA-seq) (Important)\GSE239687_RAW\*_features.tsv.gz`
- `TERT knockout endotelial (bulk + single-cell RNA-seq) (Important)\GSE239687_RAW\*_barcodes.tsv.gz`

Detected 10x-style samples:

- `GSM7670006_GaoWTSC1`
- `GSM7670007_GaoWTIP2`
- `GSM7670008_GaoKOSC3`
- `GSM7670009_GaoKOIP4`

Notes:

- Matrix Market files are Cell Ranger output.
- Best handled with a Seurat or Scanpy branch.
- For integration with the bulk project, summarize cell-type-level pseudobulk profiles first.

### GESERICK_TERT_TARGETS_DN

Status: directly usable gene set.

Useful file:

- `Firma transcriptomica TERT\GESERICK_TERT_TARGETS_DN.v2026.1.Hs.gmt`

Notes:

- Human MSigDB GMT.
- For mouse expression data, genes should be mapped carefully if using human symbols directly.

### s41467-019-12664-x.pdf

Status: useful as biological background and methods/reference support.

Notes:

- Not an expression input file.

## Priority Ranking

1. `GSE104415`: immediately usable for telomerase-active signature.
2. `GSE241725`: immediately usable for TERT KO, inflammation, and aging-related colon biology.
3. `GSE163523`: useful after merging per-sample HTSeq count files.
4. `GESERICK_TERT_TARGETS_DN`: useful for enrichment/signature interpretation.
5. `GSE239687`: powerful single-cell dataset, but should be analyzed separately or converted to pseudobulk before integration.

