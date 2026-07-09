suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(matrixStats)
})

source("R/utils.R")

datasets <- read_tsv_safely("config/datasets.tsv")
contrasts <- read_tsv_safely("config/contrasts.tsv")
gene_sets_config <- read_tsv_safely("config/gene_sets.tsv")

dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("results/qc", recursive = TRUE, showWarnings = FALSE)
dir.create("results/differential_expression", recursive = TRUE, showWarnings = FALSE)
dir.create("results/integration", recursive = TRUE, showWarnings = FALSE)
dir.create("results/enrichment", recursive = TRUE, showWarnings = FALSE)
dir.create("results/signature", recursive = TRUE, showWarnings = FALSE)

message("Loaded project configuration.")

