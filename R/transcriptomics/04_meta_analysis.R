suppressPackageStartupMessages({
  library(tidyverse)
  library(metap)
})
source("R/utils.R")

de_results <- readRDS(
  "data/processed/transcriptomics/de_results.rds"
)

de <- bind_rows(de_results)

de <- de %>%
  mutate(
    aging_effect = case_when(
      str_detect(
        contrast_id,
        regex("high|active|TERT", ignore_case = TRUE)
      ) ~ -log2FoldChange,
      TRUE ~ log2FoldChange
    )
  )

meta <- de %>%
  group_by(gene_id) %>%
  summarise(
    n_studies = n_distinct(dataset_id),
    mean_effect = mean(aging_effect, na.rm = TRUE),
    median_effect = median(aging_effect, na.rm = TRUE),
    fisher_p = ifelse(
      n() > 1,
      sumlog(pvalue)$p,
      first(pvalue)
    ),
    consistency = abs(
      sum(aging_effect > 0) -
        sum(aging_effect < 0)
    ) / n(),
    .groups = "drop"
  ) %>%
  mutate(
    meta_padj = p.adjust(
      fisher_p,
      method = "BH"
    ),
    direction = case_when(
      mean_effect > 0 ~ "aging",
      mean_effect < 0 ~ "rejuvenation",
      TRUE ~ "neutral"
    )
  ) %>%
  arrange(meta_padj)

write_table(
  meta,
  "results/transcriptomics/meta_analysis/telomere_meta.tsv"
)

saveRDS(
  meta,
  "data/processed/transcriptomics/meta_results.rds"
)

message("Meta-analysis completed")
