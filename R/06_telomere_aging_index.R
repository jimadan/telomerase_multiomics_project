suppressPackageStartupMessages({
  library(tidyverse)
})

source("R/00_setup.R")

if (!file.exists("data/processed/integrated_dataset.rds") || !file.exists("results/signature/conserved_telomerase_signature.tsv")) {
  message("Integrated dataset or conserved signature missing. Skipping Telomere Aging Index.")
} else {
  integrated <- readRDS("data/processed/integrated_dataset.rds")
  signature <- read_tsv_safely("results/signature/conserved_telomerase_signature.tsv")

  aging_up <- signature %>%
    filter(signature_class == "conserved_up") %>%
    pull(gene_id) %>%
    intersect(rownames(integrated$matrix))

  rejuvenation_up <- signature %>%
    filter(signature_class == "conserved_down") %>%
    pull(gene_id) %>%
    intersect(rownames(integrated$matrix))

  if (length(aging_up) < 3 || length(rejuvenation_up) < 3) {
    message("Not enough genes to calculate a stable Telomere Aging Index.")
  } else {
    z <- zscore_rows(integrated$matrix)

    scores <- tibble(
      sample_id = colnames(z),
      aging_component = colMeans(z[aging_up, , drop = FALSE], na.rm = TRUE),
      rejuvenation_component = colMeans(z[rejuvenation_up, , drop = FALSE], na.rm = TRUE),
      telomere_aging_index = aging_component - rejuvenation_component
    ) %>%
      left_join(integrated$metadata, by = "sample_id")

    write_table(scores, "results/signature/telomere_aging_index.tsv")

    p <- ggplot(scores, aes(group, telomere_aging_index, color = condition)) +
      geom_boxplot(outlier.shape = NA, alpha = 0.25) +
      geom_jitter(width = 0.15, size = 2) +
      theme_bw() +
      labs(title = "Telomere Aging Index", x = NULL, y = "Aging score")

    ggsave("results/signature/telomere_aging_index.png", p, width = 7, height = 5, dpi = 150)
    message("Telomere Aging Index complete.")
  }
}

