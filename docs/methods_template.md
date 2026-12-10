# Methods template and implementation notes

Use this as a reporting checklist. Replace bracketed fields with values from the actual run; do not describe an analysis as completed unless its outputs were generated and reviewed.

## Study design

This project compares mouse transcriptomic profiles from TERT perturbation studies and natural aging, together with age-associated DNA methylation profiles from a separate cohort. Transcriptomic studies include hepatocytes (GSE104415), cortical and hippocampal neurons (GSE163523), DSS-treated colon (GSE241725), and mixed mononuclear skeletal-muscle pseudobulk (GSE172410). The methylation analysis uses GSE93957 across cortex, heart, liver, and lung. These are independent studies, not matched multi-omics measurements.

Report per dataset: accession, assay, tissue/cell population, sample counts by group, biological replicate definition, exclusions, covariates, and exact contrast. For GSE172410, state that `Mononuclear_mixed` is unresolved and avoid cell-type-specific claims. Verify whether each GEO sample corresponds to an independent animal in the source study.

## Quality control and preprocessing

Report the input matrix type and any transformations actually applied. Review sample/library size, detected features, missingness, sample correlation, PCA, and relevant assay-specific QC. State whether PCA used raw, transformed, or normalized values, how variable features were selected, and whether plotted percentages refer to variance explained by the displayed PCs.

Do not claim batch correction unless it was performed and justified for the specific dataset. Document any excluded samples and the independent QC/metadata evidence supporting exclusion. For single-cell-derived pseudobulk, describe the source cell filtering and aggregation level; pseudobulk sample is the unit for age comparisons, while individual-cell counts are not independent replicates.

## Differential analysis

For each configured RNA-seq contrast, report the DESeq2 model, count filtering, effect size, multiple-testing procedure, and threshold. The scripts use DESeq2 on the raw integer count matrices; variance-stabilized matrices are used for QC, not for count-based differential testing. GSE93957 differential methylation uses limma on beta values separately by tissue. Record the exact software versions and any deviations from these configured methods.

## Enrichment and signature summaries

Report the gene-set source/version, species, identifier mapping, ranking statistic, tested universe, and enrichment method. Treat pathway enrichment and cross-study signature overlap as exploratory unless supported by a prespecified design and appropriate validation.

Describe signature scores by their exact gene set, direction, scaling, and aggregation method. Do not call a score a validated telomere-aging biomarker without independent validation.

## DNA methylation

For GSE93957, report the beta-value input, filtering, feature set, sample QC, model, and tissue-specific contrasts. Statistical testing uses logit-transformed M-values; report beta-value differences as effect sizes. The active configuration compares 41-week with 1-week samples separately in cortex, heart, liver, and lung. Confirm whether the selected matrix's sample coverage and processing support those comparisons.

When a matching complete annotation is not supplied, significant CpG coordinates are mapped against the mm10 known-gene reference. Promoter overlaps use a TSS window from 2 kb upstream to 500 bp downstream; these are CpG-to-gene mappings, not a formal enrichment test.

The age-scoring script uses `data/gene_sets/mouse_epigenetic_clock.tsv` only when supplied. Without that clock file, it averages methylation over up to 500 variable CpGs. Report this only as a dataset-derived exploratory methylation proxy, not a calibrated or validated age estimate.

## Cross-omics comparison

The project compares gene-level transcriptomic and methylation-associated results from separate, unpaired studies. It has no matched RNA and methylation measurements, no formal statistical test of the cross-omics overlap, and no independent validation of a shared signal. Therefore, the current overlap is exploratory and does not confirm a shared biological pattern or coordinated regulation. The directional summary excludes context-dependent contrasts and does not calculate pooled meta-analysis p-values. Report gene identifier harmonization and direction criteria; call the result cross-study overlap rather than sample-level multi-omics integration.

## Reproducibility

Record the repository revision, R and package versions, Snakemake version, configuration files, input checksums, commands, and output paths. The current repository does not include a single dependency lockfile, so capture the runtime environment used for the reported analysis.
