suppressPackageStartupMessages({
  library(tidyverse)
})
source("R/00_setup.R")

meta <- readRDS(
  "data/processed/meta_results.rds"
)

signature <- meta %>%
  filter(
    meta_padj < 0.05,
    n_studies >= 1
  ) %>%
  arrange(
    desc(abs(mean_effect))
  )

aging <- signature %>%
  filter(direction == "aging") %>%
  slice_head(n = 50) %>%
  mutate(class = "aging")

rejuvenation <- signature %>%
  filter(direction == "rejuvenation") %>%
  slice_head(n = 50) %>%
  mutate(class = "rejuvenation")

signature <- bind_rows(
  aging,
  rejuvenation
)

write_table(
  signature,
  "results/signature/telomere_signature.tsv"
)

message("Signature completed")
