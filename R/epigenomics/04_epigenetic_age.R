suppressPackageStartupMessages({
    library(tidyverse)
    library(data.table)
})
source("R/utils.R")

beta_file <- "data/raw/epigenomics/methylation/GSE93957_RAW/GSE93957_beta_matrix.tsv.gz"

if (!file.exists(beta_file)) {
    stop("Missing beta matrix: ", beta_file)
}

beta <- fread(
    beta_file,
    data.table = FALSE
)

rownames(beta) <- beta$CpG
beta$CpG <- NULL

beta <- as.matrix(beta)
storage.mode(beta) <- "numeric"

clock_file <- "data/gene_sets/mouse_epigenetic_clock.tsv"

if (file.exists(clock_file)) {
    clock <- fread(clock_file, data.table = FALSE)

    common <- intersect(
        rownames(beta),
        clock$CpG
    )

    if (length(common) == 0) {
        stop("No clock CpGs found in beta matrix")
    }

    age_score <- colMeans(
        beta[common, , drop = FALSE],
        na.rm = TRUE
    )

    result <- tibble(
        sample_id = names(age_score),
        epigenetic_age_score = age_score
    )
} else {
    message(
        "Clock file not found. Running CpG methylation age proxy using variable CpGs"
    )

    vars <- matrixStats::rowVars(
        beta,
        na.rm = TRUE
    )

    top_cpg <- names(sort(
        vars,
        decreasing = TRUE
    ))[1:min(500, nrow(beta))]

    age_score <- colMeans(
        beta[top_cpg, , drop = FALSE],
        na.rm = TRUE
    )

    result <- tibble(
        sample_id = names(age_score),
        epigenetic_age_score = age_score
    )
}

dir.create(
    "results/epigenomics/age",
    recursive = TRUE,
    showWarnings = FALSE
)

write_table(
    result,
    "results/epigenomics/age/GSE93957_epigenetic_age.tsv"
)

saveRDS(
    result,
    "data/processed/epigenomics/epigenetic_age_results.rds"
)

message("Epigenetic age estimation completed")
