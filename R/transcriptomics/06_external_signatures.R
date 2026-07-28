suppressPackageStartupMessages({
    library(tidyverse)
})
source("R/utils.R")

datasets_norm <- readRDS(
    "data/processed/transcriptomics/normalized_datasets.rds"
)

signature <- read_tsv_safely(
    "results/transcriptomics/signature/telomere_signature.tsv"
)

aging_genes <- signature %>%
    dplyr::filter(class == "aging") %>%
    pull(gene_id)

rejuvenation_genes <- signature %>%
    dplyr::filter(class == "rejuvenation") %>%
    pull(gene_id)

tai_list <- list()

for (obj in datasets_norm) {
    message(
        "Processing ",
        obj$dataset_id
    )

    z <- zscore_rows(
        obj$matrix
    )

    g1 <- intersect(
        aging_genes,
        rownames(z)
    )

    g2 <- intersect(
        rejuvenation_genes,
        rownames(z)
    )

    tai <- tibble(
        sample_id = colnames(z),
        aging_score = if (length(g1) > 0) {
            colMeans(z[g1, , drop = FALSE])
        } else {
            0
        },
        rejuvenation_score = if (length(g2) > 0) {
            colMeans(z[g2, , drop = FALSE])
        } else {
            0
        }
    )

    tai <- tai %>%
        mutate(
            dataset_id = obj$dataset_id,
            TAI_core =
                aging_score -
                    rejuvenation_score
        ) %>%
        left_join(
            obj$metadata,
            by = "sample_id"
        )

    tai_list[[obj$dataset_id]] <- tai
}

tai <- bind_rows(tai_list)

tai <- tai %>%
    mutate(
        TAI_extended = TAI_core
    )

write_table(
    tai,
    "results/transcriptomics/signature/telomere_aging_index.tsv"
)

saveRDS(
    tai,
    "data/processed/transcriptomics/tai_results.rds"
)

message("External signatures completed")
