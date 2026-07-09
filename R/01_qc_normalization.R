suppressPackageStartupMessages({
  library(tidyverse)
  library(ggrepel)
  library(pheatmap)
  library(DESeq2)
  library(limma)
})

source("R/00_setup.R")

normalize_dataset <- function(dataset_row) {
  dataset_id <- dataset_row$dataset_id
  expr_path <- dataset_row$expression_file
  metadata_path <- dataset_row$metadata_file

  if (dataset_row$assay_type %in% c("pending_merge", "scrna_10x")) {
    message("Skipping ", dataset_id, ": assay_type is ", dataset_row$assay_type, ". Preprocessing is required first.")
    return(NULL)
  }

  if (!file.exists(expr_path) || !file.exists(metadata_path)) {
    message("Skipping ", dataset_id, ": expression or metadata file not found.")
    return(NULL)
  }

  expr <- read_expression_matrix(expr_path)
  metadata <- read_tsv_safely(metadata_path)

  missing_samples <- setdiff(metadata$sample_id, colnames(expr))
  if (length(missing_samples) > 0) {
    stop(dataset_id, " metadata samples missing from expression matrix: ", paste(missing_samples, collapse = ", "), call. = FALSE)
  }

  expr <- expr[, metadata$sample_id, drop = FALSE]
  is_counts <- detect_count_matrix(expr)

  if (is_counts) {
    dds <- DESeqDataSetFromMatrix(
      countData = round(expr),
      colData = metadata %>% column_to_rownames("sample_id"),
      design = ~ condition
    )
    dds <- dds[rowSums(counts(dds)) >= 10, ]
    dds <- estimateSizeFactors(dds)
    norm <- assay(vst(dds, blind = TRUE))
  } else {
    norm <- expr
    if (max(norm, na.rm = TRUE) > 50) {
      norm <- log2(norm + 1)
    }
    norm <- limma::normalizeBetweenArrays(norm, method = "quantile")
  }

  sample_stats <- tibble(
    sample_id = colnames(norm),
    dataset_id = dataset_id,
    detected_features = colSums(is.finite(norm) & norm > 0),
    median_expression = apply(norm, 2, median, na.rm = TRUE)
  ) %>%
    left_join(metadata, by = c("sample_id", "dataset_id"))

  write_table(sample_stats, file.path("results/qc", paste0(dataset_id, "_sample_qc.tsv")))
  write_table(as.data.frame(norm) %>% rownames_to_column("gene_id"), file.path("data/processed", paste0(dataset_id, "_normalized.tsv")))

  pca <- prcomp(t(norm), scale. = TRUE)
  pca_df <- as_tibble(pca$x[, 1:2], rownames = "sample_id") %>%
    left_join(metadata, by = "sample_id")

  p <- ggplot(pca_df, aes(PC1, PC2, color = condition, label = sample_id)) +
    geom_point(size = 3) +
    ggrepel::geom_text_repel(max.overlaps = 20, size = 3) +
    theme_bw() +
    labs(title = paste(dataset_id, "PCA after normalization"))

  ggsave(file.path("results/qc", paste0(dataset_id, "_pca.png")), p, width = 7, height = 5, dpi = 150)

  list(dataset_id = dataset_id, matrix = norm, metadata = metadata, is_counts = is_counts)
}

normalized_datasets <- purrr::map(seq_len(nrow(datasets)), ~ normalize_dataset(datasets[.x, ]))
normalized_datasets <- purrr::compact(normalized_datasets)

saveRDS(normalized_datasets, "data/processed/normalized_datasets.rds")
message("QC and normalization complete.")
