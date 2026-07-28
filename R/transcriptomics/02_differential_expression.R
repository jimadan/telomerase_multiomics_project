suppressPackageStartupMessages({
  library(tidyverse)
  library(limma)
  library(data.table)
})

source("R/utils.R")

datasets <- read_tsv_safely("config/transcriptomics.tsv")
contrasts <- read_tsv_safely("config/transcriptomics_contrasts.tsv")

dir.create(
  "results/transcriptomics/differential_expression",
  recursive = TRUE,
  showWarnings = FALSE
)

run_limma <- function(mat, meta, test, ref) {
  keep <- meta$condition %in% c(test, ref)
  mat <- mat[, keep, drop = FALSE]
  meta <- meta[keep, , drop = FALSE]

  if (length(unique(meta$condition)) < 2) {
    message("Skipping: missing group ", test, " or ", ref)
    return(NULL)
  }

  meta$condition <- factor(
    meta$condition,
    levels = c(ref, test)
  )

  design <- model.matrix(
    ~condition,
    data = meta
  )

  if (ncol(design) < 2) {
    return(NULL)
  }

  fit <- lmFit(mat, design)
  fit <- eBayes(fit)

  res <- topTable(
    fit,
    coef = 2,
    number = Inf,
    sort.by = "P"
  )

  res <- tibble::rownames_to_column(
    as.data.frame(res),
    "gene_id"
  )

  res %>%
    dplyr::mutate(
      log2FoldChange = logFC,
      pvalue = P.Value,
      padj = adj.P.Val,
      statistic = t
    ) %>%
    dplyr::select(
      gene_id,
      log2FoldChange,
      pvalue,
      padj,
      statistic
    )
}

de_results <- list()

for (i in seq_len(nrow(contrasts))) {
  c <- contrasts[i, ]

  message(
    "\nRunning ",
    c$contrast_id
  )

  ds <- datasets %>%
    dplyr::filter(
      dataset_id == c$dataset_id
    )

  if (nrow(ds) == 0) {
    message(
      "Missing dataset: ",
      c$dataset_id
    )
    next
  }

  expr <- tryCatch(
    read_expression_matrix(
      ds$expression_file
    ),
    error = function(e) {
      message(e$message)
      NULL
    }
  )

  if (is.null(expr)) next

  meta <- tryCatch(
    read_tsv_safely(
      ds$metadata_file
    ),
    error = function(e) {
      message(e$message)
      NULL
    }
  )

  if (is.null(meta)) next

  meta$sample_id <- as.character(
    meta$sample_id
  )

  common <- intersect(
    colnames(expr),
    meta$sample_id
  )

  if (length(common) < 2) {
    message(
      "No matching samples: ",
      c$dataset_id
    )
    next
  }

  expr <- expr[, common, drop = FALSE]

  meta <- meta[
    match(
      common,
      meta$sample_id
    ), ,
    drop = FALSE
  ]

  res <- run_limma(
    expr,
    meta,
    c$test_condition,
    c$reference_condition
  )

  if (is.null(res)) next

  res <- res %>%
    dplyr::mutate(
      dataset_id = c$dataset_id,
      contrast_id = c$contrast_id,
      test_condition = c$test_condition,
      reference_condition = c$reference_condition,
      direction = dplyr::case_when(
        log2FoldChange > 0 ~ "up",
        log2FoldChange < 0 ~ "down",
        TRUE ~ "neutral"
      )
    )

  de_results[[c$contrast_id]] <- res

  write_table(
    res,
    paste0(
      "results/transcriptomics/differential_expression/",
      c$contrast_id,
      "_DE.tsv"
    )
  )
}

saveRDS(
  de_results,
  "data/processed/transcriptomics/de_results.rds"
)

if (length(de_results) > 0) {
  write_table(
    dplyr::bind_rows(de_results),
    "results/transcriptomics/differential_expression/all_DE.tsv"
  )
}

message(
  "Transcriptomic differential expression completed"
)
