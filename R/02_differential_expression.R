suppressPackageStartupMessages({
  library(tidyverse)
  library(DESeq2)
  library(limma)
})

source("R/00_setup.R")

run_limma_contrast <- function(norm, metadata, test_condition, reference_condition) {
  keep <- metadata$condition %in% c(test_condition, reference_condition)
  metadata <- metadata[keep, , drop = FALSE]
  norm <- norm[, metadata$sample_id, drop = FALSE]
  metadata$condition <- factor(metadata$condition, levels = c(reference_condition, test_condition))

  design <- model.matrix(~ condition, data = metadata)
  fit <- lmFit(norm, design)
  fit <- eBayes(fit)
  topTable(fit, coef = 2, number = Inf, sort.by = "P") %>%
    rownames_to_column("gene_id") %>%
    dplyr::rename(log2FoldChange = logFC, pvalue = P.Value, padj = adj.P.Val)
}

# class(norm)
# class(metadata)
# print(typeof(norm))
# print(typeof(metadata))

# res <- run_limma_contrast(
#   norm,
#   metadata,
#   test_condition = "KO",
#   reference_condition = "WT"
# )

# print(colnames(res))

normalized_datasets <- readRDS("data/processed/normalized_datasets.rds")

de_results <- list()

for (i in seq_len(nrow(contrasts))) {
  contrast <- contrasts[i, ]
  dataset_obj <- purrr::detect(normalized_datasets, ~ .x$dataset_id == contrast$dataset_id)

  if (is.null(dataset_obj)) {
    message("Skipping contrast ", contrast$contrast_id, ": normalized dataset not found.")
    next
  }

  result <- run_limma_contrast(
    norm = dataset_obj$matrix,
    metadata = dataset_obj$metadata,
    test_condition = contrast$test_condition,
    reference_condition = contrast$reference_condition
  ) %>%
    mutate(
      contrast_id = contrast$contrast_id,
      dataset_id = contrast$dataset_id,
      test_condition = contrast$test_condition,
      reference_condition = contrast$reference_condition,
      direction = case_when(
        log2FoldChange > 0 ~ "up_in_test",
        log2FoldChange < 0 ~ "down_in_test",
        TRUE ~ "neutral"
      )
    )

  de_results[[contrast$contrast_id]] <- result
  write_table(result, file.path("results/differential_expression", paste0(contrast$contrast_id, "_DE.tsv")))
}

combined_de <- bind_rows(de_results)
write_table(combined_de, "results/differential_expression/all_contrasts_DE.tsv")
saveRDS(de_results, "data/processed/de_results.rds")
message("Differential expression complete.")

