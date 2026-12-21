suppressPackageStartupMessages({
  library(tidyverse)
  library(DESeq2)
  library(limma)
  library(ggrepel)
  library(matrixStats)
})

source("R/utils.R")

dir.create("data/processed/transcriptomics", recursive = TRUE, showWarnings = FALSE)

datasets <- load_config(
  "config/transcriptomics.tsv",
  c("dataset_id", "expression_file", "metadata_file", "assay_type")
)

normalize_dataset <- function(row) {
  id <- row$dataset_id
  assay <- tolower(as.character(row$assay_type))
  message("Processing ", id)

  expr <- read_expression_matrix(row$expression_file)
  meta <- read_tsv_safely(row$metadata_file)
  meta$sample_id <- as.character(meta$sample_id)

  if (anyDuplicated(meta$sample_id) || anyDuplicated(colnames(expr))) {
    stop(id, ": duplicated sample identifiers")
  }
  if (!setequal(colnames(expr), meta$sample_id)) {
    stop(
      id, ": matrix and metadata sample IDs differ; matrix-only: ",
      paste(setdiff(colnames(expr), meta$sample_id), collapse = ", "),
      "; metadata-only: ", paste(setdiff(meta$sample_id, colnames(expr)), collapse = ", ")
    )
  }
  samples <- colnames(expr)[colnames(expr) %in% meta$sample_id]
  if (length(samples) < 3) stop(id, ": insufficient matching samples")

  expr <- as.matrix(expr[, samples, drop = FALSE])
  meta <- meta[match(samples, meta$sample_id), , drop = FALSE]
  if (!"condition" %in% names(meta)) stop(id, ": missing condition column")
  if (anyNA(meta$condition)) stop(id, ": missing condition labels")
  is_counts <- detect_count_matrix(expr)
  expr <- standardize_mouse_gene_ids(expr, counts = is_counts)
  if (any(!is.finite(expr))) stop(id, ": expression matrix contains missing or non-finite values")
  raw_matrix <- expr
  raw_counts <- expr
  meta$condition <- factor(meta$condition)

  # Normalization
  if (is_counts) {
    count_meta <- data.frame(
      row.names = colnames(expr),
      condition = droplevels(meta$condition)
    )
    dds <- DESeqDataSetFromMatrix(countData = round(expr), colData = count_meta, design = ~condition)
    dds <- dds[rowSums(counts(dds) >= 10) >= 2, ]
    if (nrow(dds) < 2) stop(id, ": insufficient expressed genes")
    norm <- assay(vst(dds, blind = TRUE))
  } else if (grepl("microarray", assay)) {
    norm <- normalizeBetweenArrays(expr)
  } else if (grepl("tpm|fpkm|rpkm", assay)) {
    if (any(expr < 0, na.rm = TRUE)) stop(id, ": negative abundance values")
    norm <- log2(expr + 1)
  } else {
    norm <- expr
    warning(id, ": retaining supplied expression scale; verify assay normalization")
  }

  # Remove low-variance genes
  gene_vars <- matrixStats::rowVars(norm, na.rm = TRUE)
  keep <- is.finite(gene_vars) & gene_vars > 1e-8
  norm <- norm[keep, , drop = FALSE]
  if (nrow(norm) < 2) stop(id, ": insufficient variable genes")

  # Sample QC
  qc <- tibble(
    sample_id = colnames(norm),
    dataset_id = id,
    detected_features = if (is_counts) colSums(raw_counts >= 10) else NA_integer_,
    library_size = if (is_counts) colSums(raw_counts) else NA_real_,
    median_expression = apply(norm, 2, median)
  ) %>% left_join(meta, by = "sample_id")

  write_table(qc, paste0("results/transcriptomics/qc/", id, "_QC.tsv"))

  # Sample correlation
  sample_cor <- cor(norm, method = "pearson")
  write_table(
    as.data.frame(sample_cor) %>% rownames_to_column("sample_id"),
    paste0("results/transcriptomics/qc/", id, "_correlation.tsv")
  )
  short_sample_id <- function(x) {
    ifelse(grepl("^SAMPLE_[0-9]+", x), sub("^SAMPLE_([0-9]+).*", "S\\1", x), x)
  }

  # Keep the numeric correlation matrix for reproducible pairwise QC, but
  # avoid a second clustering figure that largely duplicates the PCA.
  if (is_counts) {
    depth_plot <- qc %>%
      mutate(plot_label = short_sample_id(sample_id)) %>%
      ggplot(aes(library_size, detected_features, color = condition))
    if ("n_cells" %in% names(qc) && any(is.finite(qc$n_cells))) {
      depth_plot <- depth_plot +
        geom_point(aes(size = n_cells)) +
        scale_size_continuous(name = "Cells aggregated") +
        labs(subtitle = "Point size shows cells contributing to each pseudobulk")
    } else {
      depth_plot <- depth_plot + geom_point(size = 3)
    }
    depth_plot <- depth_plot +
      geom_text_repel(aes(label = plot_label), size = 3, max.overlaps = Inf) +
      scale_x_log10() +
      scale_y_log10() +
      labs(
        title = paste(id, "library depth and detected features"),
        x = "Library size (raw counts; log scale)",
        y = "Genes with at least 10 counts (log scale)"
      ) +
      theme_bw() +
      theme(panel.grid.minor = element_blank())
    ggsave(
      paste0("results/transcriptomics/qc/", id, "_library_QC.png"),
      depth_plot,
      width = 8, height = 6, dpi = 300
    )
  }

  # PCA using the 1,000 most variable genes. Keep the global plot to show
  # major tissue effects, and add within-region PCA only when regions differ.
  plot_pca <- function(mat, plot_meta, title = NULL) {
    gene_vars <- matrixStats::rowVars(mat)
    top_idx <- head(order(gene_vars, decreasing = TRUE), min(1000, nrow(mat)))
    pca <- prcomp(
      t(mat[top_idx, , drop = FALSE]),
      center = TRUE,
      scale. = FALSE
    )
    percentVar <- 100 * pca$sdev^2 / sum(pca$sdev^2)

    pca_df <- as_tibble(pca$x[, 1:2, drop = FALSE], rownames = "sample_id") %>%
      left_join(plot_meta, by = "sample_id") %>%
      mutate(plot_label = short_sample_id(sample_id))

    p <- ggplot(
      pca_df,
      aes(PC1, PC2, color = condition, label = plot_label)
    ) +
      geom_point(size = 3.5) +
      geom_text_repel(size = 3, max.overlaps = Inf) +
      labs(
        title = title,
        x = paste0("PC1: ", round(percentVar[1], 1), "% variance"),
        y = paste0("PC2: ", round(percentVar[2], 1), "% variance")
      ) +
      theme_bw() +
      theme(panel.grid.minor = element_blank())

    if ("batch" %in% names(pca_df) && dplyr::n_distinct(pca_df$batch) > 1) {
      p <- p + aes(shape = batch)
    }
    p
  }

  p <- plot_pca(norm, meta)
  ggsave(
    paste0("results/transcriptomics/qc/", id, "_PCA.png"),
    p,
    width = 8, height = 6, dpi = 300
  )

  region_field <- if (
    "region" %in% names(meta) && dplyr::n_distinct(meta$region) > 1
  ) {
    "region"
  } else if (
    "tissue" %in% names(meta) && dplyr::n_distinct(meta$tissue) > 1
  ) {
    "tissue"
  } else {
    NULL
  }

  if (!is.null(region_field)) {
    regions <- unique(as.character(meta[[region_field]]))
    for (region in regions) {
      region_samples <- meta$sample_id[
        as.character(meta[[region_field]]) == region
      ]
      if (length(region_samples) < 3) next

      region_meta <- meta[meta$sample_id %in% region_samples, , drop = FALSE]
      region_mat <- norm[, region_samples, drop = FALSE]
      region_label <- gsub("[^A-Za-z0-9_-]+", "_", region)
      region_plot <- plot_pca(
        region_mat,
        region_meta,
        title = paste(id, "-", region)
      )

      ggsave(
        paste0(
          "results/transcriptomics/qc/", id,
          "_PCA_region_", region_label, ".png"
        ),
        region_plot,
        width = 8, height = 6, dpi = 300
      )
    }
  }

  list(
    dataset_id = id,
    matrix = norm,
    raw_matrix = raw_matrix,
    is_counts = is_counts,
    metadata = meta
  )
}

normalized_datasets <- map(
  seq_len(nrow(datasets)),
  ~ normalize_dataset(datasets[.x, ])
)

saveRDS(
  normalized_datasets,
  "data/processed/transcriptomics/normalized_datasets.rds"
)
message("Transcriptomics normalization completed")
