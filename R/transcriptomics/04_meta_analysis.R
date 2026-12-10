suppressPackageStartupMessages(library(tidyverse))
source("R/utils.R")

de <- readRDS("data/processed/transcriptomics/de_results.rds") %>% bind_rows()
dataset_config <- read_tsv_safely("config/transcriptomics.tsv") %>%
  select(dataset_id, expected_signature)

# Only datasets with a prespecified aging or rejuvenation direction contribute
# to this exploratory consensus. Context-dependent perturbations remain in the
# per-contrast DE results and are not forced onto an aging axis.
consensus <- de %>%
  left_join(dataset_config, by = "dataset_id") %>%
  filter(expected_signature %in% c("natural_aging", "rejuvenation")) %>%
  mutate(aging_axis_effect = if_else(
    expected_signature == "rejuvenation",
    -log2FoldChange,
    log2FoldChange
  )) %>%
  group_by(dataset_id, gene_id) %>%
  summarise(aging_axis_effect = mean(aging_axis_effect, na.rm = TRUE), .groups = "drop") %>%
  group_by(gene_id) %>%
  summarise(
    n_studies = n_distinct(dataset_id),
    mean_effect = mean(aging_axis_effect, na.rm = TRUE),
    median_effect = median(aging_axis_effect, na.rm = TRUE),
    direction_consistency = max(
      mean(aging_axis_effect > 0),
      mean(aging_axis_effect < 0)
    ),
    direction = case_when(
      mean_effect > 0 ~ "aging_axis_up",
      mean_effect < 0 ~ "aging_axis_down",
      TRUE ~ "neutral"
    ),
    .groups = "drop"
  ) %>%
  arrange(desc(n_studies), desc(direction_consistency), desc(abs(mean_effect)))

dir.create("results/transcriptomics/meta_analysis", recursive = TRUE, showWarnings = FALSE)
write_table(consensus, "results/transcriptomics/meta_analysis/telomere_meta.tsv")
saveRDS(consensus, "data/processed/transcriptomics/meta_results.rds")
message("Exploratory cross-study directional summary completed; no pooled meta-analysis p-values were calculated")
