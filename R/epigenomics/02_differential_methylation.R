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

run_dmp <- function(mat, meta, test, ref, tissue) {
    if (!"sample_id" %in% colnames(meta)) stop("Missing sample_id in epigenomics_samples.tsv")
    tissue <- trimws(as.character(tissue))
    if ("organ" %in% names(meta) && !is.na(tissue) && nzchar(tissue)) {
        meta <- meta[trimws(as.character(meta$organ)) == tissue, , drop = FALSE]
    }
    keep <- meta$sample_id %in% colnames(mat) & meta$condition %in% c(test, ref)
    meta <- meta[keep, , drop = FALSE]
    mat <- mat[, meta$sample_id, drop = FALSE]
    if (ncol(mat) < 4 || any(table(factor(meta$condition, levels = c(ref, test))) < 2)) {
        message("Skipping contrast with fewer than two samples per group: ", tissue, " ", ref, " vs ", test)
        return(NULL)
    }

    if (any(!is.finite(mat), na.rm = TRUE) || any(mat < 0 | mat > 1, na.rm = TRUE)) {
        stop("Methylation matrix must contain finite beta values in [0, 1]")
    }
    meta$condition <- factor(meta$condition, levels = c(ref, test))
    design <- model.matrix(~ 0 + condition, meta)
    colnames(design) <- make.names(levels(meta$condition))

    contrast <- makeContrasts(
        contrasts = paste0(make.names(test), "-", make.names(ref)),
        levels = design
    )

    epsilon <- 1e-5
    bounded <- pmin(pmax(mat, epsilon), 1 - epsilon)
    m_values <- log2(bounded / (1 - bounded))
    fit <- lmFit(m_values, design)
    fit <- contrasts.fit(fit, contrast)
    fit <- eBayes(fit)

    tab <- topTable(fit, number = Inf, sort.by = "P")
    if (!nrow(tab)) {
        return(NULL)
    }

    beta_test <- rowMeans(mat[, meta$condition == test, drop = FALSE], na.rm = TRUE)
    beta_ref <- rowMeans(mat[, meta$condition == ref, drop = FALSE], na.rm = TRUE)
    tab %>%
        rownames_to_column("probe_id") %>%
        mutate(
            pvalue = P.Value,
            padj = adj.P.Val,
            beta_difference = unname(beta_test[probe_id] - beta_ref[probe_id])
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
        c$reference_condition,
        c$tissue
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

if (length(results) == 0L) stop("No methylation contrasts produced results")
write_table(bind_rows(results), "results/epigenomics/DMP/all_DMP.tsv")

message("Differential methylation completed")
