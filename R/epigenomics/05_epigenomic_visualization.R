suppressPackageStartupMessages({
    library(tidyverse)
    library(pheatmap)
    library(viridis)
})
source("R/utils.R")

outdir <- "results/epigenomics/figures"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
theme_set(theme_bw(base_size = 12))

qc_files <- list.files("results/epigenomics/qc", pattern = "_QC.tsv$", full.names = TRUE)

if (length(qc_files) > 0) {
    qc <- map_dfr(qc_files, read_tsv, show_col_types = FALSE)
    if (all(c("dataset_id", "mean_methylation") %in% names(qc))) {
        p <- ggplot(qc, aes(dataset_id, mean_methylation, fill = dataset_id)) +
            geom_boxplot() +
            theme(axis.text.x = element_text(angle = 45, hjust = 1))
        ggsave(file.path(outdir, "QC_mean_methylation.png"), p, width = 8, height = 5, dpi = 300)
    }
    if (all(c("dataset_id", "detected_sites") %in% names(qc))) {
        p <- ggplot(qc, aes(dataset_id, detected_sites, fill = dataset_id)) +
            geom_boxplot() +
            theme(axis.text.x = element_text(angle = 45, hjust = 1))
        ggsave(file.path(outdir, "QC_detected_CpGs.png"), p, width = 8, height = 5, dpi = 300)
    }
}

dmp_file <- "results/epigenomics/DMP/all_DMP.tsv"

if (file.exists(dmp_file)) {
    dmp <- read_tsv(dmp_file, show_col_types = FALSE)

    if (all(c("logFC", "padj") %in% names(dmp))) {
        dmp$significance <- ifelse(dmp$padj < 0.05, "significant", "ns")
        p <- ggplot(dmp, aes(logFC, -log10(padj), color = significance)) +
            geom_point(alpha = .4) +
            theme_bw()
        ggsave(file.path(outdir, "DMP_volcano.png"), p, width = 7, height = 6, dpi = 300)
    }

    id_col <- intersect(c("probe_id", "CpG", "cpg", "ID", "id", "feature"), names(dmp))

    if (length(id_col) > 0) {
        top <- dmp %>%
            filter(!is.na(padj)) %>%
            arrange(padj) %>%
            distinct(.data[[id_col[1]]], .keep_all = TRUE) %>%
            slice_head(n = 50)

        mat <- top %>%
            dplyr::select(where(is.numeric)) %>%
            as.matrix()

        rownames(mat) <- top[[id_col[1]]]

        pheatmap(mat, filename = file.path(outdir, "DMP_top50_heatmap.png"), width = 8, height = 10)
    }
}

reg_file <- "results/epigenomics/DMR/promoter_enrichment.tsv"

if (file.exists(reg_file)) {
    reg <- read_tsv(reg_file, show_col_types = FALSE)
    region_col <- intersect(c("region", "annotation"), names(reg))

    if (length(region_col) > 0) {
        reg[[region_col[1]]] <- vapply(reg[[region_col[1]]], function(x) paste(unlist(x), collapse = ";"), character(1))

        reg_plot <- reg %>%
            filter(!is.na(.data[[region_col[1]]])) %>%
            group_by(.data[[region_col[1]]]) %>%
            summarise(n = n(), .groups = "drop")

        p <- ggplot(reg_plot, aes(reorder(.data[[region_col[1]]], n), n)) +
            geom_col(fill = "steelblue") +
            coord_flip() +
            theme_bw()

        ggsave(file.path(outdir, "regulatory_annotation.png"), p, width = 8, height = 5, dpi = 300)
    }
}

age_file <- "results/epigenomics/epigenetic_age.tsv"

if (file.exists(age_file)) {
    age <- read_tsv(age_file, show_col_types = FALSE)
    num <- names(age)[sapply(age, is.numeric)]

    if (length(num) > 0) {
        p <- ggplot(age, aes(seq_along(.data[[num[1]]]), .data[[num[1]]])) +
            geom_point(size = 2) +
            theme_bw()

        ggsave(file.path(outdir, "epigenetic_age.png"), p, width = 7, height = 5, dpi = 300)
    }
}

message("Epigenomic visualization completed")
