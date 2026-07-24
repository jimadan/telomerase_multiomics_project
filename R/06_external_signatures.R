suppressPackageStartupMessages({
    library(tidyverse)
    library(org.Mm.eg.db)
    library(AnnotationDbi)
})

source("R/00_setup.R")

datasets_norm <- readRDS("data/processed/normalized_datasets.rds")
gs <- read_tsv_safely("config/gene_sets.tsv")

tert_file <- gs %>%
    filter(gene_set_id == "GESERICK_TERT_TARGETS_DN") %>%
    pull(file_or_collection)

if (length(tert_file) == 0 || !file.exists(tert_file[1])) {
    stop("No TERT gene set found")
}

tert_genes <- unique(unlist(load_gmt(tert_file[1])))

tert_results <- list()

for (obj in datasets_norm) {
    message("Processing ", obj$dataset_id)

    genes <- rownames(obj$matrix)

    if (any(grepl("^ENSMUSG", genes))) {
        symbols <- mapIds(
            org.Mm.eg.db,
            keys = genes,
            keytype = "ENSEMBL",
            column = "SYMBOL",
            multiVals = "first"
        )

        rownames(obj$matrix) <- ifelse(
            is.na(symbols),
            genes,
            symbols
        )
    }

    z <- zscore_rows(obj$matrix)

    detected <- intersect(
        tert_genes,
        rownames(z)
    )

    message(
        "Detected TERT genes: ",
        length(detected)
    )

    score <- if (length(detected) > 0) {
        colMeans(
            z[detected, , drop = FALSE],
            na.rm = TRUE
        )
    } else {
        rep(NA_real_, ncol(z))
    }

    tert_results[[obj$dataset_id]] <- tibble(
        sample_id = colnames(z),
        dataset_id = obj$dataset_id,
        TERT_TARGET_DN_score = score,
        detected_TERT_genes = length(detected)
    )
}

tert_score <- bind_rows(tert_results)

write_table(
    tert_score,
    "results/tables/tert_target_score.tsv"
)

saveRDS(
    tert_score,
    "data/processed/tert_target_score.rds"
)

message("External TERT signature completed")
