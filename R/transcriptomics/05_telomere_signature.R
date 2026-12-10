suppressPackageStartupMessages(library(tidyverse))
source("R/utils.R")

meta <- readRDS("data/processed/transcriptomics/meta_results.rds")
signature <- meta %>%
  filter(n_studies >= 2, is.finite(mean_effect), direction_consistency >= 0.75) %>%
  arrange(desc(abs(mean_effect)))

aging_up <- signature %>%
  filter(direction == "aging_axis_up") %>%
  slice_head(n = 50) %>%
  mutate(class = "aging_axis_up")

aging_down <- signature %>%
  filter(direction == "aging_axis_down") %>%
  slice_head(n = 50) %>%
  mutate(class = "aging_axis_down")

signature <- bind_rows(aging_up, aging_down)
write_table(signature, "results/transcriptomics/signature/telomere_signature.tsv")
saveRDS(signature, "data/processed/transcriptomics/telomere_signature.rds")
message("Exploratory cross-study candidate signature completed")
