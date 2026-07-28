suppressPackageStartupMessages({
    library(tidyverse)
})
source("R/utils.R")

dmp_file <- "data/processed/epigenomics/dmp_results.rds"
anno_file <- "data/gene_sets/mm10_cpg_annotation.tsv"
outdir <- "results/epigenomics/DMR"

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

dmp <- readRDS(dmp_file) %>% bind_rows()

if ("padj" %in% colnames(dmp)) {
    dmp <- dmp %>% dplyr::filter(!is.na(padj), padj < 0.05)
} else if ("adj.P.Val" %in% colnames(dmp)) {
    dmp <- dmp %>% dplyr::filter(!is.na(adj.P.Val), adj.P.Val < 0.05)
} else {
    stop("No adjusted p-value column found")
}

anno <- read_tsv(anno_file, show_col_types = FALSE)
colnames(anno) <- make.names(colnames(anno))

gene_col <- intersect(c("gene_id", "gene", "Gene", "SYMBOL", "symbol", "entrez_id", "ENTREZID"), colnames(anno))
probe_col <- intersect(c("probe_id", "CpG", "cpg", "Probe_ID", "ID"), colnames(anno))

if (length(gene_col) == 0) stop("No gene column found: ", paste(colnames(anno), collapse = ","))
if (length(probe_col) == 0) stop("No CpG/probe column found: ", paste(colnames(anno), collapse = ","))

anno <- anno[, c(probe_col[1], gene_col[1], setdiff(colnames(anno), c(probe_col[1], gene_col[1])))]
colnames(anno)[1:2] <- c("probe_id", "gene_id")

sig <- dmp %>%
    left_join(anno, by = "probe_id") %>%
    dplyr::filter(!is.na(gene_id))

write_table(sig, file.path(outdir, "annotated_DMP_gene_mapping.tsv"))

if ("region" %in% colnames(sig)) {
    promoters <- sig %>% dplyr::filter(region %in% c("promoter", "TSS200", "TSS1500"))
} else {
    promoters <- sig
}

write_table(promoters, file.path(outdir, "promoter_enrichment.tsv"))

message("Regulatory enrichment completed")
