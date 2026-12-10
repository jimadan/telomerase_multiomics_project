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
    # Define a readable summary for small groups while retaining every sample value.
    required <- c("sample_id", "dataset_id", "condition", score)
    missing <- setdiff(required, names(df))
    if (length(missing) > 0) {
        stop("Cannot plot ", score, "; missing columns: ", paste(missing, collapse = ", "))
    }

    p <- df %>%
        dplyr::filter(is.finite(.data[[score]])) %>%
        ggplot(aes(condition, .data[[score]], colour = condition)) +
        geom_boxplot(alpha = .2, outlier.shape = NA, width = .55) +
        geom_jitter(width = .12, height = 0, size = 2.4, alpha = .85) +
        facet_wrap(~dataset_id, scales = "free_x", ncol = 1) +
        scale_x_discrete(labels = function(x) stringr::str_wrap(x, width = 14)) +
        scale_colour_viridis_d() +
        labs(x = NULL, y = y,
            subtitle = "Exploratory score; compare conditions within each dataset, not score magnitudes across studies.") +
        theme_bw(base_size = 12) +
        theme(legend.position = "none", strip.text = element_text(face = "bold"))

    ggsave(out, p, width = 10,
        height = max(7, 2.8 * dplyr::n_distinct(df$dataset_id)), dpi = 300)
}

plot_score(
    tai,
    "TAI_core",
    "Exploratory aging-axis expression score",
    "results/transcriptomics/figures/TAI_core.png"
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
