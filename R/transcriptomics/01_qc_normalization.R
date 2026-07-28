suppressPackageStartupMessages({
  library(tidyverse)
  library(DESeq2)
  library(limma)
  library(ggrepel)
})
source("R/utils.R")

datasets <- load_config(
  "config/transcriptomics.tsv",
  c("dataset_id", "expression_file", "metadata_file", "assay_type")
)

normalize_dataset <- function(row) {
  id <- row$dataset_id
  message("Processing ", id)

  expr <- read_expression_matrix(row$expression_file)
  meta <- read_tsv_safely(row$metadata_file)

  meta$sample_id <- as.character(meta$sample_id)

  samples <- intersect(colnames(expr), meta$sample_id)

  if (length(samples) == 0) {
    stop(id, ": no matching samples")
  }

  expr <- expr[, samples, drop = FALSE]
  meta <- meta[match(samples, meta$sample_id), , drop = FALSE]

  meta <- meta %>%
    mutate(across(where(is.character), as.factor))

  if (detect_count_matrix(expr)) {
    dds <- DESeqDataSetFromMatrix(
      round(expr),
      meta,
      design = ~condition
    )

    dds <- dds[rowSums(counts(dds)) >= 10, ]

    norm <- assay(
      vst(dds, blind = TRUE)
    )
  } else {
    norm <- expr

    if (max(norm, na.rm = TRUE) > 50) {
      norm <- log2(norm + 1)
    }

    norm <- normalizeBetweenArrays(norm)
  }

  norm <- norm[rowVars(norm) > 1e-8, , drop = FALSE]

  qc <- tibble(
    sample_id = colnames(norm),
    dataset_id = id,
    detected_features = colSums(norm > 0),
    median_expression = apply(norm, 2, median)
  ) %>%
    left_join(meta, by = "sample_id")

  write_table(
    qc,
    paste0(
      "results/transcriptomics/qc/",
      id,
      "_QC.tsv"
    )
  )

  pca <- prcomp(t(norm), scale. = TRUE)

  pca_df <- as_tibble(
    pca$x[, 1:2],
    rownames = "sample_id"
  ) %>%
    left_join(meta, by = "sample_id")

  p <- ggplot(
    pca_df,
    aes(PC1, PC2, color = condition, label = sample_id)
  ) +
    geom_point(size = 3) +
    geom_text_repel(size = 3) +
    theme_bw()

  ggsave(
    paste0(
      "results/transcriptomics/qc/",
      id,
      "_PCA.png"
    ),
    p,
    width = 7,
    height = 5,
    dpi = 150
  )

  list(
    dataset_id = id,
    matrix = norm,
    metadata = meta
  )
}

normalized_datasets <- map(
  seq_len(nrow(datasets)),
  ~ normalize_dataset(datasets[.x, ])
)

saveRDS(
  normalized_datasets,
  "data/processed/transcriptomics/normalized_datasets.rds"
)

message("Transcriptomics normalization completed")
