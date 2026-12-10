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

standardize_mouse_gene_ids <- function(m, counts = FALSE) {
  ids <- rownames(m)
  if (is.null(ids) || !any(grepl("^ENSMUSG", ids))) return(m)

  if (!requireNamespace("AnnotationDbi", quietly = TRUE) ||
      !requireNamespace("org.Mm.eg.db", quietly = TRUE)) {
    stop("AnnotationDbi and org.Mm.eg.db are required to map Ensembl gene IDs")
  }

  clean_ids <- sub("\\.[0-9]+$", "", ids)
  ensembl_ids <- unique(clean_ids[grepl("^ENSMUSG", clean_ids)])
  valid_keys <- intersect(
    ensembl_ids,
    AnnotationDbi::keys(org.Mm.eg.db::org.Mm.eg.db, keytype = "ENSEMBL")
  )
  symbols <- setNames(character(), character())
  if (length(valid_keys) > 0L) {
    symbols <- AnnotationDbi::mapIds(
      org.Mm.eg.db::org.Mm.eg.db,
      keys = valid_keys,
      keytype = "ENSEMBL",
      column = "SYMBOL",
      multiVals = "first"
    )
  }
  mapped <- unname(symbols[clean_ids])
  target_ids <- ifelse(is.na(mapped) | !nzchar(mapped), clean_ids, mapped)

  if (anyDuplicated(target_ids)) {
    collapsed <- rowsum(m, group = target_ids, reorder = FALSE)
    if (!counts) {
      n_per_gene <- table(factor(target_ids, levels = rownames(collapsed)))
      collapsed <- collapsed / as.numeric(n_per_gene)
    }
    m <- collapsed
  } else {
    rownames(m) <- target_ids
  }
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

  if (length(unique(meta$condition)) < 2) {
    stop("Comparison requires two groups.")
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
