suppressPackageStartupMessages({
    library(tidyverse)
    library(viridis)
})
source("R/utils.R")

dir.create(
    "results/transcriptomics/figures",
    recursive = TRUE,
    showWarnings = FALSE
)

theme_set(
    theme_bw(base_size = 12)
)

tai <- readRDS(
    "data/processed/transcriptomics/tai_results.rds"
)

plot_score <- function(df, score, y, out) {
    p <- df %>%
        dplyr::filter(
            is.finite(.data[[score]])
        ) %>%
        ggplot(
            aes(
                condition,
                .data[[score]],
                colour = condition
            )
        ) +
        geom_boxplot(
            alpha = .25
        ) +
        geom_jitter(
            width = .15,
            size = 2
        ) +
        facet_wrap(
            ~dataset_id,
            scales = "free"
        ) +
        scale_colour_viridis_d() +
        labs(
            x = NULL,
            y = y
        )

    ggsave(
        out,
        p,
        width = 10,
        height = 5,
        dpi = 300
    )
}

plot_score(
    tai,
    "TAI_core",
    "Telomere Aging Index",
    "results/transcriptomics/figures/TAI_core.png"
)

plot_score(
    tai,
    "TAI_extended",
    "Extended Telomere Aging Index",
    "results/transcriptomics/figures/TAI_extended.png"
)

if (file.exists(
    "data/processed/transcriptomics/de_results.rds"
)) {
    de <- readRDS(
        "data/processed/transcriptomics/de_results.rds"
    ) %>%
        bind_rows()

    p <- ggplot(
        de,
        aes(
            log2FoldChange,
            -log10(padj),
            colour = direction
        )
    ) +
        geom_point(alpha = .5) +
        facet_wrap(
            ~contrast_id
        )

    ggsave(
        "results/transcriptomics/figures/DE_volcano.png",
        p,
        width = 10,
        height = 8,
        dpi = 300
    )
}

message(
    "Transcriptomics visualization completed"
)
