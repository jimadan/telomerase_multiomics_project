suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(limma)
  library(matrixStats)
})
source("R/utils.R")

cfg_candidates <- c("config/epigenomics_datasets.tsv", "config/epigenomics.tsv", "config/methylation_datasets.tsv", "config/datasets_epigenomics.tsv")
cfg <- cfg_candidates[file.exists(cfg_candidates)][1]
if (is.na(cfg)) stop("No epigenomics configuration file found")

meta_cfg <- fread(cfg, data.table = FALSE)

samples_cfg <- read_tsv_safely("config/epigenomics_samples.tsv")

dir.create("results/epigenomics/qc", recursive = TRUE, showWarnings = FALSE)
dir.create("data/processed/epigenomics", recursive = TRUE, showWarnings = FALSE)

read_beta_matrix <- function(path) {
  if (!file.exists(path)) stop("Missing beta matrix: ", path)
  message("Reading beta matrix")
  x <- fread(path, data.table = FALSE)
  m <- as.matrix(x[, -1])
  rownames(m) <- x[[1]]
  storage.mode(m) <- "numeric"
  m
}

read_array_matrix <- function(path) {
  if (!file.exists(path)) stop("Missing file: ", path)
  x <- fread(path, sep = "\t", quote = "", fill = TRUE, data.table = FALSE)
  num <- which(sapply(x, function(z) sum(is.finite(suppressWarnings(as.numeric(z)))) > 20))
  if (length(num) < 2) stop("Cannot detect methylation columns")
  id <- setdiff(seq_len(ncol(x)), num)[1]
  m <- as.matrix(data.frame(lapply(x[num], as.numeric)))
  rownames(m) <- make.unique(as.character(x[[id]]))
  storage.mode(m) <- "numeric"
  m
}

normalize_methylation <- function(row) {
  id <- row$dataset_id
  message("Processing ", id)

  if (row$data_type == "WGBS") {
    m <- read_beta_matrix(row$file)
  } else {
    m <- read_array_matrix(row$file)
  }

  message("Matrix ", nrow(m), " CpGs x ", ncol(m), " samples")

  m <- m[rowVars(m, na.rm = TRUE) > 0, , drop = FALSE]

  if (row$data_type != "WGBS") {
    m <- normalizeBetweenArrays(m)
  }

  meta <- samples_cfg %>%
    dplyr::filter(dataset_id == id, sample_id %in% colnames(m))

  meta <- meta[match(colnames(m), meta$sample_id), ]

  qc <- tibble(
    sample_id = colnames(m),
    dataset_id = id,
    mean_methylation = colMeans(m, na.rm = TRUE),
    detected_sites = colSums(is.finite(m))
  )

  fwrite(qc, paste0("results/epigenomics/qc/", id, "_QC.tsv"), sep = "\t")

  if (ncol(m) > 2) {
    pca <- prcomp(t(m), scale. = TRUE)
    pca_df <- data.frame(
      PC1 = pca$x[, 1],
      PC2 = pca$x[, 2],
      sample_id = rownames(pca$x)
    )

    ggsave(
      paste0("results/epigenomics/qc/", id, "_PCA.png"),
      ggplot(pca_df, aes(PC1, PC2)) +
        geom_point(size = 3) +
        theme_bw(),
      width = 6, height = 5, dpi = 300
    )
  }

  list(
    dataset_id = id,
    matrix = m,
    metadata = meta
  )
}

methylation_results <- map(seq_len(nrow(meta_cfg)), ~ normalize_methylation(meta_cfg[.x, ]))
names(methylation_results) <- meta_cfg$dataset_id

saveRDS(methylation_results, "data/processed/epigenomics/methylation_normalized.rds")

message("Epigenomic QC completed")
