suppressPackageStartupMessages({
    library(tidyverse)
    library(AnnotationDbi)
    library(org.Mm.eg.db)
})
source("R/utils.R")

datasets_norm <- readRDS(
    "data/processed/transcriptomics/normalized_datasets.rds"
)

gs <- read_tsv_safely(
    "config/gene_sets.tsv"
)

tert_file <- gs %>%
    dplyr::filter(
        gene_set_id == "GESERICK_TERT_TARGETS_DN"
    ) %>%
    pull(file_or_collection)

if (length(tert_file) == 0 ||
    !file.exists(tert_file[1])) {
    stop("No TERT gene set found")
}

tert_genes <- unique(
    unlist(
        load_gmt(tert_file[1])
    )
)

tert_results <- list()

for (obj in datasets_norm) {
    message(
        "Processing ",
        obj$dataset_id
    )

    mat <- obj$matrix

    genes <- rownames(mat)

    if (any(grepl("^ENSMUSG", genes))) {
        symbols <- mapIds(
            org.Mm.eg.db,
            keys = genes,
            keytype = "ENSEMBL",
            column = "SYMBOL",
            multiVals = "first"
        )

        rownames(mat) <- ifelse(
            is.na(symbols),
            genes,
            symbols
        )
    }

    z <- zscore_rows(mat)

    detected <- intersect(
        tert_genes,
        rownames(z)
    )

    score <- if (length(detected) > 0) {
        colMeans(
            z[detected, , drop = FALSE],
            na.rm = TRUE
        )
    } else {
        rep(
            NA_real_,
            ncol(z)
        )
    }

    tert_results[[obj$dataset_id]] <- tibble(
        sample_id = colnames(z),
        dataset_id = obj$dataset_id,
        TERT_TARGET_DN_score = score,
        detected_TERT_genes = length(detected)
    )
}

tert_score <- bind_rows(
    tert_results
)

write_table(
    tert_score,
    "results/transcriptomics/signature/tert_target_score.tsv"
)

saveRDS(
    tert_score,
    "data/processed/transcriptomics/tert_target_score.rds"
)

message("TERT signature completed")
