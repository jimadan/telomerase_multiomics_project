suppressPackageStartupMessages({
  library(data.table)
  library(tidyverse)
})

project_path <- function(...) {
  file.path(getwd(), ...)
}

read_tsv_safely <- function(path) {
  if (!file.exists(path)) {
    stop("Missing file: ", path, call. = FALSE)
  }
  data.table::fread(path, data.table = FALSE)
}

read_expression_matrix <- function(path) {
  expr <- read_tsv_safely(path)
  if (ncol(expr) < 2) {
    stop("Expression matrix must contain a gene column and at least one sample column: ", path, call. = FALSE)
  }
  gene_col <- names(expr)[1]

  expr <- expr %>%
    dplyr::rename(gene_id = dplyr::all_of(gene_col)) %>%
    dplyr::distinct(gene_id, .keep_all = TRUE)
  mat <- expr %>%
    column_to_rownames("gene_id") %>%
    as.matrix()
  storage.mode(mat) <- "numeric"
  mat
}

write_table <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(x, path, sep = "\t")
}

detect_count_matrix <- function(mat) {
  finite_values <- mat[is.finite(mat)]
  if (length(finite_values) == 0) {
    return(FALSE)
  }
  all(finite_values >= 0) && mean(abs(finite_values - round(finite_values)) < 1e-8) > 0.98
}

zscore_rows <- function(mat) {
  centered <- sweep(mat, 1, rowMeans(mat, na.rm = TRUE), "-")
  scaled <- sweep(centered, 1, matrixStats::rowSds(mat, na.rm = TRUE), "/")
  scaled[!is.finite(scaled)] <- 0
  scaled
}

load_gmt <- function(path) {
  lines <- readLines(path, warn = FALSE)
  sets <- strsplit(lines, "\t")
  names(sets) <- vapply(sets, `[[`, character(1), 1)
  lapply(sets, function(x) unique(x[-c(1, 2)]))
}

