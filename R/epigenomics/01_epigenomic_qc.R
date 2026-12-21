suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(limma)
  library(matrixStats)
})
source("R/utils.R")

cfg <- "config/epigenomics.tsv"
meta_cfg <- read_tsv_safely(cfg)
required_cfg <- c("dataset_id", "file", "data_type")
if (length(setdiff(required_cfg, names(meta_cfg))) > 0) {
  stop("Epigenomics configuration requires: ", paste(required_cfg, collapse = ", "))
}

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

  # Keep the QC plot's methylation summary aligned with the exploratory age
  # proxy: both use the same top 500 variable CpGs and beta-value matrix.
  site_vars <- matrixStats::rowVars(m, na.rm = TRUE)
  variable_sites <- which(is.finite(site_vars))
  top_sites <- head(
    variable_sites[order(site_vars[variable_sites], decreasing = TRUE)],
    500L
  )
  mean_variable_CpG_methylation_proxy <- colMeans(m[top_sites, , drop = FALSE], na.rm = TRUE)

  if (row$data_type != "WGBS") {
    m <- normalizeBetweenArrays(m)
  }

  meta <- samples_cfg %>%
    dplyr::filter(dataset_id == id, sample_id %in% colnames(m))

  if (nrow(meta) != ncol(m)) {
    stop(id, ": sample metadata does not match all methylation matrix columns")
  }

  meta <- meta[match(colnames(m), meta$sample_id), ]

  qc <- tibble(
    sample_id = colnames(m),
    dataset_id = id,
    mean_methylation = colMeans(m, na.rm = TRUE),
    mean_variable_CpG_methylation_proxy = mean_variable_CpG_methylation_proxy,
    detected_sites = colSums(is.finite(m))
  ) %>%
    left_join(meta, by = c("sample_id", "dataset_id"))

  fwrite(qc, paste0("results/epigenomics/qc/", id, "_QC.tsv"), sep = "\t")

  if (ncol(m) > 2) {
    # Beta values share the same scale, so center CpGs without scaling them.
    # Restrict PCA to the most variable complete sites to reduce noise and
    # make the fitted feature set explicit in the plot and score table.
    complete_sites <- rowSums(is.finite(m)) == ncol(m)
    complete_m <- m[complete_sites, , drop = FALSE]
    site_vars <- matrixStats::rowVars(complete_m)
    variable_sites <- which(is.finite(site_vars) & site_vars > 0)
    n_pca_sites <- min(5000L, length(variable_sites))
    if (n_pca_sites < 2L) stop(id, ": fewer than two complete variable CpG sites for PCA")
    top_sites <- variable_sites[order(site_vars[variable_sites], decreasing = TRUE)][
      seq_len(n_pca_sites)
    ]

    pca <- prcomp(
      t(complete_m[top_sites, , drop = FALSE]),
      center = TRUE,
      scale. = FALSE
    )
    variance_percent <- 100 * pca$sdev^2 / sum(pca$sdev^2)
    pca_df <- as_tibble(pca$x[, 1:2, drop = FALSE], rownames = "sample_id") %>%
      left_join(meta, by = "sample_id") %>%
      mutate(
        age_label = if ("age" %in% names(.)) as.character(age) else as.character(condition),
        organ_label = if ("organ" %in% names(.)) as.character(organ) else "Unspecified"
      )
    age_levels <- pca_df %>%
      distinct(age_label) %>%
      mutate(age_numeric = suppressWarnings(as.numeric(gsub("[^0-9.]", "", age_label)))) %>%
      arrange(age_numeric, age_label) %>%
      pull(age_label)
    pca_df$age_label <- factor(pca_df$age_label, levels = age_levels)

    pca_scores <- pca_df %>%
      mutate(
        PC1_variance_percent = variance_percent[1],
        PC2_variance_percent = variance_percent[2],
        PCA_CpGs = n_pca_sites,
        PCA_method = "Top variable complete beta-value CpGs; centered, not scaled"
      )
    fwrite(
      pca_scores,
      paste0("results/epigenomics/qc/", id, "_PCA_scores.tsv"),
      sep = "\t"
    )

    pca_plot <- ggplot(
      pca_df,
      aes(PC1, PC2, color = age_label)
    ) +
      geom_point(size = 3.2, alpha = 0.9) +
      labs(
        title = paste(id, "methylation PCA"),
        subtitle = paste0(
          "Joint PCA across organs; shared axes. Top ",
          format(n_pca_sites, big.mark = ","),
          " complete variable CpGs; centered beta values (not scaled). Sample IDs are in the score TSV."
        ),
        x = paste0("PC1 (", sprintf("%.1f", variance_percent[1]), "% variance)"),
        y = paste0("PC2 (", sprintf("%.1f", variance_percent[2]), "% variance)"),
        color = "Age",
        caption = "Each point is one sample. The PCA was computed jointly across organs; distances summarize methylation-profile similarity across the selected CpGs."
      ) +
      facet_wrap(~organ_label, ncol = 2) +
      theme_bw() +
      theme(
        panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold"),
        plot.caption = element_text(hjust = 0)
      )

    ggsave(
      paste0("results/epigenomics/qc/", id, "_PCA.png"),
      pca_plot,
      width = 12, height = 9, dpi = 300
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
