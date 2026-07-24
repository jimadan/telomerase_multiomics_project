suppressPackageStartupMessages(library(tidyverse))
source("R/00_setup.R")

datasets_norm <- readRDS("data/processed/normalized_datasets.rds")
signature <- read_tsv_safely("results/signature/telomere_signature.tsv")

aging_genes <- signature %>%
    filter(class == "aging") %>%
    pull(gene_id)
rejuvenation_genes <- signature %>%
    filter(class == "rejuvenation") %>%
    pull(gene_id)

tai_list <- list()

for (obj in datasets_norm) {
    message("Processing ", obj$dataset_id)

    z <- zscore_rows(obj$matrix)

    g1 <- intersect(aging_genes, rownames(z))
    g2 <- intersect(rejuvenation_genes, rownames(z))

    tai <- tibble(
        sample_id = colnames(z),
        aging_score = if (length(g1) > 0) colMeans(z[g1, , drop = FALSE]) else 0,
        rejuvenation_score = if (length(g2) > 0) colMeans(z[g2, , drop = FALSE]) else 0
    )

    tai$dataset_id <- obj$dataset_id
    tai$TAI_core <- tai$aging_score - tai$rejuvenation_score

    tai <- tai %>%
        left_join(obj$metadata, by = "sample_id") %>%
        mutate(
            dataset_id = obj$dataset_id,
            TAI_core = ifelse(is.finite(TAI_core), TAI_core, 0)
        )

    tai_list[[obj$dataset_id]] <- tai
}

tai <- bind_rows(tai_list)

tai$TAI_extended <- tai$TAI_core

write_table(
    tai,
    "results/tai/telomere_aging_index.tsv"
)

saveRDS(
    tai,
    "data/processed/tai_results.rds"
)

message("TAI completed")
