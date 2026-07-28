suppressPackageStartupMessages({
    library(data.table)
    library(tidyverse)
})

source("R/utils.R")

input_dir <- "data/raw/epigenomics/methylation/GSE93957_RAW"
out_dir <- "data/processed/epigenomics/methylation"

dir.create(
    out_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

files <- list.files(
    input_dir,
    pattern = "\\.cov\\.txt\\.gz$",
    full.names = TRUE
)

message(
    "Found ",
    length(files),
    " WGBS files"
)

read_bismark_cov <- function(file, min_cov = 10) {
    message(
        "Reading ",
        basename(file)
    )

    x <- fread(
        file,
        header = FALSE
    )

    setnames(
        x,
        c(
            "chr",
            "start",
            "end",
            "percent",
            "meth",
            "unmeth"
        )
    )

    x <- x[
        (meth + unmeth) >= min_cov
    ]

    x[, CpG := paste0(chr, ":", start)]

    sample_id <- sub(
        "\\.cov\\.txt\\.gz",
        "",
        basename(file)
    )

    out <- data.table(
        CpG = x$CpG,
        beta = x$meth / (x$meth + x$unmeth)
    )

    setnames(
        out,
        "beta",
        sample_id
    )

    out[
        !duplicated(CpG)
    ]
}

beta_list <- lapply(
    files,
    read_bismark_cov
)

beta_matrix <- Reduce(
    function(x, y) {
        merge(
            x,
            y,
            by = "CpG",
            all = FALSE
        )
    },
    beta_list
)

rownames(beta_matrix) <- beta_matrix$CpG

beta_matrix$CpG <- NULL

beta_matrix <- as.matrix(beta_matrix)

storage.mode(beta_matrix) <- "numeric"

saveRDS(
    beta_matrix,
    file.path(
        out_dir,
        "GSE93957_beta_matrix.rds"
    )
)

fwrite(
    data.frame(
        CpG = rownames(beta_matrix),
        beta_matrix
    ),
    file.path(
        out_dir,
        "GSE93957_beta_matrix.tsv.gz"
    ),
    sep = "\t"
)

message(
    "Finished. Matrix: ",
    nrow(beta_matrix),
    " CpGs x ",
    ncol(beta_matrix),
    " samples"
)
