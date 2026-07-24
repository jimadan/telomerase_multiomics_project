suppressPackageStartupMessages({
    library(tidyverse)
    library(viridis)
    library(pheatmap)
})
source("R/00_setup.R")

dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

theme_set(theme_bw(base_size = 12) + theme(
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "grey90")
))

pal <- scale_colour_viridis_d(option = "turbo")

tai <- readRDS("data/processed/tai_results.rds")
if (is.list(tai)) tai <- bind_rows(tai)

tai <- tai %>%
    mutate(
        dataset_id = factor(dataset_id),
        condition = factor(condition)
    )

plot_score <- function(df, score, ylabel, outfile) {
    p <- df %>%
        filter(is.finite(.data[[score]])) %>%
        ggplot(aes(condition, .data[[score]], colour = condition)) +
        geom_boxplot(alpha = .25, outlier.shape = NA) +
        geom_jitter(width = .15, size = 2) +
        facet_wrap(~dataset_id, scales = "free") +
        pal +
        labs(x = NULL, y = ylabel)

    ggsave(outfile, p, width = 10, height = 5, dpi = 300)
}

plot_score(
    tai, "TAI_core",
    "Telomere Aging Index",
    "results/figures/TAI_core.png"
)

plot_score(
    tai, "TAI_extended",
    "Extended Telomere Aging Index",
    "results/figures/TAI_extended.png"
)


if (file.exists("data/processed/tert_target_score.rds")) {
    tert <- readRDS("data/processed/tert_target_score.rds")

    tert <- tert %>%
        left_join(tai %>% dplyr::select(sample_id, dataset_id, condition),
            by = c("sample_id", "dataset_id")
        )

    p <- ggplot(
        tert,
        aes(condition, TERT_TARGET_DN_score, colour = condition)
    ) +
        geom_boxplot(alpha = .25) +
        geom_jitter(width = .15, size = 2) +
        facet_wrap(~dataset_id, scales = "free") +
        pal +
        labs(x = NULL, y = "TERT target DN score")

    ggsave("results/figures/TERT_target_score.png",
        p,
        width = 10, height = 5, dpi = 300
    )
}


if (file.exists("data/processed/de_results.rds")) {
    de <- readRDS("data/processed/de_results.rds") %>% bind_rows()

    p <- ggplot(
        de,
        aes(log2FoldChange, -log10(padj), colour = direction)
    ) +
        geom_point(alpha = .5) +
        geom_hline(yintercept = -log10(.05), linetype = 2) +
        facet_wrap(~contrast_id) +
        theme_bw()

    ggsave("results/figures/DE_volcano.png",
        p,
        width = 10, height = 8, dpi = 300
    )
}


if (file.exists("data/processed/meta_results.rds")) {
    meta <- readRDS("data/processed/meta_results.rds")

    p <- ggplot(
        meta,
        aes(mean_effect, -log10(meta_padj), colour = direction)
    ) +
        geom_point(alpha = .6) +
        geom_hline(yintercept = -log10(.05), linetype = 2) +
        geom_vline(xintercept = c(-1, 1), linetype = 2)

    ggsave("results/figures/meta_volcano.png",
        p,
        width = 6, height = 5, dpi = 300
    )
}


if (file.exists("results/enrichment/all_fgsea.tsv")) {
    fg <- read_tsv("results/enrichment/all_fgsea.tsv",
        show_col_types = FALSE
    )

    top_fg <- fg %>%
        group_by(contrast_id) %>%
        slice_min(padj, n = 10) %>%
        ungroup()

    p <- ggplot(
        top_fg,
        aes(reorder(pathway, NES), NES, colour = padj)
    ) +
        geom_point(size = 3) +
        coord_flip() +
        facet_wrap(~contrast_id, scales = "free") +
        scale_colour_viridis_c()

    ggsave("results/figures/FGSEA_dotplot.png",
        p,
        width = 10, height = 8, dpi = 300
    )
}


norm <- readRDS("data/processed/normalized_datasets.rds")

for (obj in norm) {
    pca <- prcomp(t(obj$matrix), scale. = TRUE)

    df <- as.data.frame(pca$x[, 1:2])
    df$sample_id <- rownames(df)

    df <- df %>%
        left_join(obj$metadata, by = "sample_id")

    p <- ggplot(
        df,
        aes(PC1, PC2, colour = condition, label = sample_id)
    ) +
        geom_point(size = 3) +
        labs(title = obj$dataset_id)

    ggsave(
        paste0(
            "results/figures/",
            obj$dataset_id, "_PCA.png"
        ),
        p,
        width = 6, height = 5, dpi = 300
    )
}

message("All figures generated successfully")
