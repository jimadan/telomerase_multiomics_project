suppressPackageStartupMessages({
  library(data.table)
  library(tidyverse)
  library(matrixStats)
  library(limma)
})

read_tsv_safely <- function(path) {
  if (!file.exists(path)) stop("Missing file: ", path)
  fread(path, data.table = FALSE)
}

write_table <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  fwrite(x, path, sep = "\t")
}

read_expression_matrix <- function(path) {
  x <- read_tsv_safely(path)
  colnames(x)[1] <- "gene_id"
  x <- x %>% distinct(gene_id, .keep_all = TRUE)
  m <- x %>%
    column_to_rownames("gene_id") %>%
    as.matrix()
  storage.mode(m) <- "numeric"
  m
}

detect_count_matrix <- function(m) {
  x <- m[is.finite(m)]
  all(x >= 0) && mean(abs(x - round(x)) < 1e-8) > 0.98
}

zscore_rows <- function(m) {
  m <- m[rowVars(m, na.rm = TRUE) > 0, , drop = FALSE]
  m <- sweep(m, 1, rowMeans(m, na.rm = TRUE), "-")
  m <- sweep(m, 1, rowSds(m, na.rm = TRUE), "/")
  m[!is.finite(m)] <- 0
  m
}

load_gmt <- function(path) {
  x <- strsplit(readLines(path, warn = FALSE), "\t")
  x <- x[nchar(sapply(x, `[`, 1)) > 0]
  names(x) <- sapply(x, `[`, 1)
  lapply(x, function(y) unique(y[-c(1, 2)]))
}

run_limma <- function(mat, meta, test, ref) {
  keep <- meta$condition %in% c(test, ref)

  mat <- mat[, keep, drop = FALSE]
  meta <- meta[keep, , drop = FALSE]

  print(table(meta$condition))

  if (ncol(mat) < 2) {
    stop("Not enough samples")
  }

  meta$condition <- droplevels(
    factor(meta$condition,
      levels = c(ref, test)
    )
  )

  design <- model.matrix(~condition, meta)

  fit <- lmFit(mat, design)
  fit <- eBayes(fit)

  topTable(
    fit,
    coef = 2,
    number = Inf,
    sort.by = "P"
  ) %>%
    rownames_to_column("gene_id")
}

load_config <- function(path, required_cols = NULL) {
  x <- read_tsv_safely(path)

  if (!is.null(required_cols)) {
    miss <- setdiff(required_cols, names(x))

    if (length(miss) > 0) {
      stop(
        basename(path),
        " missing: ",
        paste(miss, collapse = ", ")
      )
    }
  }

  x
}
