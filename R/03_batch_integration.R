suppressPackageStartupMessages({
  library(tidyverse)
  library(limma)
  library(sva)
})

source("R/00_setup.R")

normalized_datasets <- readRDS("data/processed/normalized_datasets.rds")

if (length(normalized_datasets) < 2) {
  message("Integration requires at least two normalized datasets. Skipping.")
} else {
  common_genes <- Reduce(intersect, purrr::map(normalized_datasets, ~ rownames(.x$matrix)))

  combined_matrix <- purrr::map(normalized_datasets, function(x) {
    mat <- x$matrix[common_genes, , drop = FALSE]
    colnames(mat) <- paste(x$dataset_id, colnames(mat), sep = "__")
    mat
  }) %>%
    do.call(cbind, .)

  combined_metadata <- purrr::map_dfr(normalized_datasets, function(x) {
    x$metadata %>%
      mutate(
        original_sample_id = sample_id,
        sample_id = paste(x$dataset_id, sample_id, sep = "__")
      )
  })

  batch <- combined_metadata$dataset_id
  design <- model.matrix(~ group + condition, data = combined_metadata)
  corrected <- limma::removeBatchEffect(combined_matrix, batch = batch, design = design)

  write_table(as.data.frame(combined_matrix) %>% rownames_to_column("gene_id"), "results/integration/combined_normalized_matrix.tsv")
  write_table(as.data.frame(corrected) %>% rownames_to_column("gene_id"), "results/integration/batch_corrected_matrix.tsv")
  write_table(combined_metadata, "results/integration/combined_metadata.tsv")

  pca <- prcomp(t(corrected), scale. = TRUE)
  pca_df <- as_tibble(pca$x[, 1:2], rownames = "sample_id") %>%
    left_join(combined_metadata, by = "sample_id")

  p <- ggplot(pca_df, aes(PC1, PC2, color = group, shape = dataset_id)) +
    geom_point(size = 3) +
    theme_bw() +
    labs(title = "Integrated telomerase perturbation PCA")

  ggsave("results/integration/integrated_pca.png", p, width = 7, height = 5, dpi = 150)
  saveRDS(list(matrix = corrected, metadata = combined_metadata), "data/processed/integrated_dataset.rds")
  message("Batch correction and integration complete.")
}

