rm(list = ls())
options(stringsAsFactors = FALSE, scipen = 999)
set.seed(1234)

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
})

source("R/utils.R")

load_config <- function(path, required_cols = NULL) {
  x <- read_tsv_safely(path)
  if (!is.null(required_cols)) {
    miss <- setdiff(required_cols, colnames(x))
    if (length(miss) > 0) {
      stop(basename(path), " missing: ", paste(miss, collapse = ", "))
    }
  }
  x
}

datasets <- load_config(
  "config/datasets.tsv",
  c("dataset_id", "expression_file", "metadata_file", "assay_type")
)

contrasts <- load_config(
  "config/contrasts.tsv",
  c(
    "contrast_id",
    "dataset_id",
    "test_condition",
    "reference_condition"
  )
)

gene_sets_config <- load_config(
  "config/gene_sets.tsv",
  c("source", "file_or_collection")
)

dirs <- c(
  "data/processed",
  "results/qc",
  "results/differential_expression",
  "results/enrichment",
  "results/meta_analysis",
  "results/signature",
  "results/tai",
  "results/figures",
  "results/tables"
)

walk(dirs, ~ dir.create(.x, recursive = TRUE, showWarnings = FALSE))

message("Project initialized")
