suppressPackageStartupMessages({
  library(tidyverse)
  library(DESeq2)
  library(limma)
})

source("R/utils.R")

datasets <- read_tsv_safely("config/transcriptomics.tsv")
contrasts <- read_tsv_safely("config/transcriptomics_contrasts.tsv")
normalized_file <- "data/processed/transcriptomics/normalized_datasets.rds"
if (!file.exists(normalized_file)) stop("Missing normalized datasets: ", normalized_file)
normalized <- readRDS(normalized_file)
names(normalized) <- vapply(normalized, `[[`, character(1), "dataset_id")

dir.create("results/transcriptomics/differential_expression", recursive = TRUE, showWarnings = FALSE)

run_contrast <- function(obj, test, ref) {
  meta <- obj$metadata
  if (!all(c("sample_id", "condition") %in% names(meta))) {
    stop(obj$dataset_id, ": metadata requires sample_id and condition")
  }
  keep <- meta$condition %in% c(test, ref)
  meta <- meta[keep, , drop = FALSE]
  if (sum(meta$condition == test) < 2L || sum(meta$condition == ref) < 2L) {
    stop(obj$dataset_id, ": at least two samples per contrast group are required")
  }

  if (isTRUE(obj$is_counts)) {
    mat <- obj$raw_matrix[, meta$sample_id, drop = FALSE]
    count_meta <- data.frame(
      row.names = meta$sample_id,
      condition = factor(meta$condition, levels = c(ref, test))
    )
    dds <- DESeqDataSetFromMatrix(
      countData = round(mat),
      colData = count_meta,
      design = ~condition
    )
    dds <- dds[rowSums(counts(dds) >= 10) >= 2, ]
    if (nrow(dds) < 2L) stop(obj$dataset_id, ": too few expressed genes")
    dds <- DESeq(dds, quiet = TRUE)
    tab <- as.data.frame(results(dds, contrast = c("condition", test, ref)))
    tibble(
      gene_id = rownames(tab),
      log2FoldChange = tab$log2FoldChange,
      pvalue = tab$pvalue,
      padj = tab$padj,
      statistic = tab$stat
    )
  } else {
    mat <- obj$matrix[, meta$sample_id, drop = FALSE]
    meta$condition <- factor(meta$condition, levels = c(ref, test))
    design <- model.matrix(~condition, data = meta)
    fit <- eBayes(lmFit(mat, design))
    tab <- topTable(fit, coef = 2, number = Inf, sort.by = "P")
    tibble(
      gene_id = rownames(tab),
      log2FoldChange = tab$logFC,
      pvalue = tab$P.Value,
      padj = tab$adj.P.Val,
      statistic = tab$t
    )
  }
}

de_results <- list()
for (i in seq_len(nrow(contrasts))) {
  contrast <- contrasts[i, ]
  id <- as.character(contrast$dataset_id)
  if (is.null(normalized[[id]])) stop("No normalized data for dataset: ", id)
  message("Running ", contrast$contrast_id)

  result <- run_contrast(
    normalized[[id]],
    as.character(contrast$test_condition),
    as.character(contrast$reference_condition)
  ) %>%
    mutate(
      dataset_id = id,
      contrast_id = as.character(contrast$contrast_id),
      test_condition = as.character(contrast$test_condition),
      reference_condition = as.character(contrast$reference_condition),
      direction = case_when(
        log2FoldChange > 0 ~ "up",
        log2FoldChange < 0 ~ "down",
        TRUE ~ "neutral"
      )
    )

  de_results[[as.character(contrast$contrast_id)]] <- result
  write_table(
    result,
    file.path("results/transcriptomics/differential_expression", paste0(contrast$contrast_id, "_DE.tsv"))
  )
}

if (length(de_results) == 0L) stop("No transcriptomic contrasts were analyzed")
saveRDS(de_results, "data/processed/transcriptomics/de_results.rds")
write_table(bind_rows(de_results), "results/transcriptomics/differential_expression/all_DE.tsv")
message("Transcriptomic differential expression completed")
