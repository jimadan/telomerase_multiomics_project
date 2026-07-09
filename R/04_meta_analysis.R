suppressPackageStartupMessages({
  library(tidyverse)
})

source("R/00_setup.R")

de_results <- readRDS("data/processed/de_results.rds")

if (length(de_results) == 0) {
  message("No differential expression results found. Skipping meta-analysis.")
} else {
  meta_input <- bind_rows(de_results)

  meta <- meta_input %>%
    mutate(
      signed_score = sign(log2FoldChange) * -log10(pmax(pvalue, 1e-300)),
      telomerase_model = case_when(
        stringr::str_detect(
          contrast_id,
          stringr::regex("KO", ignore_case = TRUE)
        ) ~ "loss_of_telomerase",
        stringr::str_detect(
          contrast_id,
          stringr::regex("high|active", ignore_case = TRUE)
        ) ~ "telomerase_activation",
        TRUE ~ "other"
      )
    ) %>%
    group_by(gene_id) %>%
    summarise(
      n_contrasts = n(),
      mean_log2FoldChange = mean(log2FoldChange, na.rm = TRUE),
      median_log2FoldChange = median(log2FoldChange, na.rm = TRUE),
      mean_signed_score = mean(signed_score, na.rm = TRUE),
      min_padj = min(padj, na.rm = TRUE),
      up_votes = sum(log2FoldChange > 0, na.rm = TRUE),
      down_votes = sum(log2FoldChange < 0, na.rm = TRUE),
      consistency = abs(up_votes - down_votes) / n_contrasts,
      .groups = "drop"
    ) %>%
    arrange(desc(consistency), min_padj)

  write_table(meta, "results/signature/telomerase_meta_signature.tsv")

  conserved <- meta %>%
    filter(n_contrasts >= 2, consistency >= 0.75, is.finite(min_padj)) %>%
    mutate(signature_class = if_else(mean_log2FoldChange > 0, "conserved_up", "conserved_down"))

  write_table(conserved, "results/signature/conserved_telomerase_signature.tsv")
  saveRDS(meta, "data/processed/meta_signature.rds")
  message("Meta-analysis complete.")
}

