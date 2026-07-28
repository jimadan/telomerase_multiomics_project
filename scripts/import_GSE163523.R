library(tidyverse)

input_dir <- "data/raw/GSE163523"

files <- list.files(
    input_dir,
    pattern = "\\.tsv$",
    full.names = TRUE
)

if (!length(files)) stop("No TSV files found")

expr_list <- lapply(files, function(f) {
    x <- read_tsv(f, show_col_types = FALSE)

    colnames(x)[1:2] <- c("gene_id", "count")

    sample_id <- basename(f) %>%
        str_remove("\\.tsv$") %>%
        str_remove("^GSM[0-9]+_") %>%
        str_remove("\\.mouse.*$")

    x <- x %>%
        select(gene_id, count) %>%
        filter(!grepl("^__", gene_id))

    colnames(x)[2] <- sample_id

    x
})

expr <- purrr::reduce(
    expr_list,
    full_join,
    by = "gene_id"
)

expr[is.na(expr)] <- 0

expr <- expr %>%
    group_by(gene_id) %>%
    summarise(
        across(everything(), sum),
        .groups = "drop"
    )

write_tsv(
    expr,
    "data/raw/RNA/GSE163523_expression.tsv"
)

message(
    "Created expression matrix: ",
    nrow(expr),
    " genes x ",
    ncol(expr) - 1,
    " samples"
)
