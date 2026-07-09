# Methods Template

## Study Design

This project integrated transcriptomic datasets representing telomerase activation and telomerase loss-of-function states. Telomerase-active models were interpreted as longevity-like or rejuvenation-like perturbations, whereas telomerase knockout models were interpreted as senescence-like or aging-like perturbations.

## Quality Control and Normalization

Expression matrices were inspected for sample-level library size, feature detection, missing values, and outlier structure using PCA and sample correlation. RNA-seq count data were normalized using DESeq2 size factors and variance-stabilizing transformation. Microarray or already-normalized expression matrices were log-transformed if required and analyzed using limma.

## Differential Expression

Differential expression was performed within each dataset using the contrast specified in the project configuration. RNA-seq count datasets were analyzed using DESeq2, while normalized expression datasets were analyzed using limma. Genes were ranked by signed statistical evidence using log fold change and adjusted p value.

## Integration and Batch Correction

Normalized log-scale matrices were intersected by shared gene identifiers and combined across datasets. Batch effects were modeled by dataset identifier and corrected using limma removeBatchEffect or ComBat when appropriate.

## Pathway Analysis

Gene set enrichment analysis was performed using curated telomerase, aging, p53, mTOR, inflammatory, metabolic, and cancer-related pathways.

## Telomere Aging Index

A Telomere Aging Index was computed as the difference between average standardized expression of conserved senescence-up genes and conserved rejuvenation-up genes.

