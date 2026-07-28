suppressPackageStartupMessages({
  library(tidyverse)
})

source("R/utils.R")

meta <- readRDS(
  "data/processed/transcriptomics/meta_results.rds"
)

signature <- meta %>%
  dplyr::filter(
    meta_padj < 0.05,
    n_studies >= 1
  ) %>%
  dplyr::arrange(
    dplyr::desc(abs(mean_effect))
  )

aging <- signature %>%
  dplyr::filter(
    direction == "aging"
  ) %>%
  dplyr::slice_head(
    n = 50
  ) %>%
  dplyr::mutate(
    class = "aging"
  )

rejuvenation <- signature %>%
  dplyr::filter(
    direction == "rejuvenation"
  ) %>%
  dplyr::slice_head(
    n = 50
  ) %>%
  dplyr::mutate(
    class = "rejuvenation"
  )

signature <- dplyr::bind_rows(
  aging,
  rejuvenation
)

write_table(
  signature,
  "results/transcriptomics/signature/telomere_signature.tsv"
)

saveRDS(
  signature,
  "data/processed/transcriptomics/telomere_signature.rds"
)

message(
  "Telomere signature completed"
)
