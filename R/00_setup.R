options(stringsAsFactors = FALSE, scipen = 999)
set.seed(1234)

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
})

source("R/utils.R")

transcriptomics <- load_config(
  "config/transcriptomics.tsv",
  c("dataset_id", "expression_file", "metadata_file", "assay_type")
)

transcriptomics_contrasts <- load_config(
  "config/transcriptomics_contrasts.tsv",
  c("contrast_id", "dataset_id", "test_condition", "reference_condition")
)

epigenomics <- load_config(
  "config/epigenomics.tsv"
)

epigenomics_contrasts <- load_config(
  "config/epigenomics_contrasts.tsv"
)

gene_sets_config <- load_config(
  "config/gene_sets.tsv",
  c("source", "file_or_collection")
)

dirs <- c(
  "data/raw",
  "data/processed",
  "data/processed/transcriptomics",
  "data/processed/epigenomics",
  "data/processed/integration",
  "results/transcriptomics/qc",
  "results/transcriptomics/differential_expression",
  "results/transcriptomics/enrichment",
  "results/transcriptomics/meta_analysis",
  "results/transcriptomics/signature",
  "results/epigenomics/qc",
  "results/epigenomics/DMP",
  "results/epigenomics/DMR",
  "results/epigenomics/epigenetic_age",
  "results/integration",
  "results/integration/figures"
)

walk(dirs, ~ dir.create(.x, recursive = TRUE, showWarnings = FALSE))

message("Project initialized")
