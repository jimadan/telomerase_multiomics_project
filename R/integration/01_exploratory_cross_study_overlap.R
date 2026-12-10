suppressPackageStartupMessages(library(tidyverse))
source("R/utils.R")

tx_file <- "results/transcriptomics/signature/telomere_signature.tsv"
promoter_file <- "results/epigenomics/DMR/promoter_DMP_gene_mapping.tsv"
if (!file.exists(tx_file)) stop("Missing transcriptomic candidate signature: ", tx_file)
if (!file.exists(promoter_file)) stop("Missing promoter-annotated methylation results: ", promoter_file)

tx <- read_tsv_safely(tx_file)
promoter <- read_tsv_safely(promoter_file)
if (!"gene_id" %in% names(tx)) stop("Transcriptomic signature has no gene_id")

if (all(c("gene_id", "contrast_id", "beta_difference", "padj") %in% names(promoter))) {
  epi_by_gene <- promoter %>%
    filter(!is.na(gene_id), nzchar(gene_id)) %>%
    group_by(gene_id, contrast_id) %>%
    summarise(
      significant_CpGs = n_distinct(probe_id),
      median_methylation_effect = median(beta_difference, na.rm = TRUE),
      best_CpG_FDR = min(padj, na.rm = TRUE),
      .groups = "drop"
    )
  overlap <- inner_join(tx, epi_by_gene, by = "gene_id")
} else {
  overlap <- tibble(
    gene_id = character(),
    class = character(),
    contrast_id = character(),
    significant_CpGs = integer(),
    median_methylation_effect = double(),
    best_CpG_FDR = double()
  )
}

overlap <- overlap %>% mutate(
  evidence_status = "exploratory_unpaired_cross_study_overlap",
  samples_paired_across_assays = FALSE,
  formal_overlap_test_performed = FALSE,
  independent_validation_performed = FALSE
)

write_table(overlap, "results/integration/exploratory_cross_study_gene_overlap.tsv")
saveRDS(overlap, "results/integration/exploratory_cross_study_gene_overlap.rds")
message("Wrote exploratory cross-study candidate overlap; this is not confirmatory multi-omics evidence")
