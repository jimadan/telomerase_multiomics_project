suppressPackageStartupMessages({
    library(tidyverse)
    library(data.table)
    library(limma)
})

source("R/utils.R")

norm_file <- "data/processed/epigenomics/methylation_normalized.rds"
if (!file.exists(norm_file)) stop("Missing: ", norm_file)

meth <- readRDS(norm_file)

samples <- read_tsv_safely("config/epigenomics_samples.tsv")
contrasts <- read_tsv_safely("config/epigenomics_contrasts.tsv")

outdir <- "results/epigenomics/DMP"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

run_dmp <- function(mat, meta, test, ref) {
    if (!"sample_id" %in% colnames(meta)) stop("Missing sample_id in epigenomics_samples.tsv")
    keep <- meta$sample_id %in% colnames(mat) & meta$condition %in% c(test, ref)
    meta <- meta[keep, , drop = FALSE]
    mat <- mat[, meta$sample_id, drop = FALSE]
    if (ncol(mat) < 2 || length(unique(meta$condition)) < 2) {
        return(NULL)
    }

    meta$condition <- factor(meta$condition, levels = c(ref, test))
    design <- model.matrix(~ 0 + condition, meta)
    colnames(design) <- make.names(levels(meta$condition))

    contrast <- makeContrasts(
        contrasts = paste0(make.names(test), "-", make.names(ref)),
        levels = design
    )

    fit <- lmFit(mat, design)
    fit <- contrasts.fit(fit, contrast)
    fit <- eBayes(fit)

    tab <- topTable(fit, number = Inf, sort.by = "P")
    if (!nrow(tab)) {
        return(NULL)
    }

    tab %>%
        rownames_to_column("probe_id") %>%
        mutate(
            pvalue = P.Value,
            padj = adj.P.Val
        )
}

results <- list()

for (i in seq_len(nrow(contrasts))) {
    c <- contrasts[i, ]

    message("Running ", c$contrast_id)

    if (is.null(meth[[c$dataset_id]])) {
        message("Missing dataset ", c$dataset_id)
        next
    }

    obj <- meth[[c$dataset_id]]

    res <- run_dmp(
        obj$matrix,
        samples %>% dplyr::filter(dataset_id == c$dataset_id),
        c$test_condition,
        c$reference_condition
    )

    if (is.null(res)) next

    res <- res %>%
        mutate(
            dataset_id = c$dataset_id,
            contrast_id = c$contrast_id
        )

    results[[c$contrast_id]] <- res

    write_table(
        res,
        paste0(
            outdir, "/",
            c$contrast_id,
            "_DMP.tsv"
        )
    )
}

saveRDS(
    results,
    "data/processed/epigenomics/dmp_results.rds"
)

write_table(
    bind_rows(results),
    "results/epigenomics/DMP/all_DMP.tsv"
)

message("Differential methylation completed")
