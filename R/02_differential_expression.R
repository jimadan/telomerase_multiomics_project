suppressPackageStartupMessages({
  library(tidyverse)
  library(limma)
})
source("R/00_setup.R")

run_limma <- function(mat, meta, test, ref) {
  keep <- meta$condition %in% c(test, ref)

  mat <- mat[, keep, drop = FALSE]
  meta <- meta[keep, , drop = FALSE]

  meta$condition <- factor(
    meta$condition,
    levels = c(ref, test)
  )

  design <- model.matrix(
    ~condition,
    meta
  )

  fit <- lmFit(
    mat,
    design
  )

  fit <- eBayes(fit)

  topTable(
    fit,
    coef = 2,
    number = Inf,
    sort.by = "P"
  ) %>%
    rownames_to_column("gene_id") %>%
    dplyr::rename(
      log2FoldChange = logFC,
      pvalue = P.Value,
      padj = adj.P.Val,
      statistic = t
    )
}

norm <- readRDS(
  "data/processed/normalized_datasets.rds"
)

de_results <- list()

for (i in seq_len(nrow(contrasts))) {
  c <- contrasts[i, ]

  obj <- detect(
    norm,
    ~ .x$dataset_id == c$dataset_id
  )

  if (is.null(obj)) next

  region <- if ("region" %in% colnames(c)) c$region else NULL


  cat("\nContrast:", c$contrast_id, "\n")
  print(c$test_condition)
  print(c$reference_condition)
  print(table(obj$metadata$condition))

  res <- run_limma(
    obj$matrix,
    obj$metadata,
    c$test_condition,
    c$reference_condition
  ) %>%
    mutate(
      dataset_id = c$dataset_id,
      contrast_id = c$contrast_id,
      test_condition = c$test_condition,
      reference_condition = c$reference_condition,
      direction = case_when(
        log2FoldChange > 0 ~ "up",
        log2FoldChange < 0 ~ "down",
        TRUE ~ "neutral"
      )
    )

  de_results[[c$contrast_id]] <- res

  write_table(
    res,
    paste0(
      "results/differential_expression/",
      c$contrast_id,
      "_DE.tsv"
    )
  )
}

saveRDS(
  de_results,
  "data/processed/de_results.rds"
)

write_table(
  bind_rows(de_results),
  "results/differential_expression/all_DE.tsv"
)

message("DE completed")
