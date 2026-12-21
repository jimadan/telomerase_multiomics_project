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

# Plot the ranked pathway results produced by 03_enrichment.R. Show the
# strongest pathways by FDR, or the lowest-FDR pathways when none pass 0.05.
enrichment_file <- "results/transcriptomics/enrichment/all_fgsea.tsv"
if (file.exists(enrichment_file)) {
    enrichment <- read_tsv_safely(enrichment_file)
    required <- c("pathway", "padj", "NES", "contrast_id")
    missing <- setdiff(required, names(enrichment))
    if (length(missing) > 0) {
        stop("Enrichment results are missing columns: ", paste(missing, collapse = ", "))
    }

    enrichment <- enrichment %>%
        filter(is.finite(NES), is.finite(padj)) %>%
        group_by(contrast_id, pathway) %>%
        slice_min(order_by = padj, n = 1, with_ties = FALSE) %>%
        ungroup() %>%
        mutate(
            neg_log10_fdr = -log10(pmax(padj, .Machine$double.xmin)),
            pathway_label = stringr::str_replace_all(pathway, "_", " ")
        )

    if (nrow(enrichment) > 0) {
        # Use the same pathways and numeric scales in the overview and the
        # per-contrast plots so visual positions and colors are comparable.
        selected_enrichment <- enrichment %>%
            group_by(contrast_id) %>%
            group_modify(~ {
                candidates <- .x
                if (any(candidates$padj < 0.05, na.rm = TRUE)) {
                    candidates <- candidates %>% filter(padj < 0.05)
                }
                slice_min(candidates, order_by = padj, n = 10, with_ties = FALSE)
            }) %>%
            ungroup()
        nes_limits <- range(selected_enrichment$NES, finite = TRUE)
        fdr_limits <- range(selected_enrichment$neg_log10_fdr, finite = TRUE)

        plot_pathways <- function(dat, title, subtitle = NULL) {
            shown <- dat %>%
                arrange(NES) %>%
                mutate(pathway_label = factor(pathway_label, levels = pathway_label))

            ggplot(shown, aes(x = NES, y = pathway_label, color = neg_log10_fdr)) +
                geom_vline(xintercept = 0, color = "grey75", linewidth = 0.4) +
                geom_point(size = 3) +
                scale_x_continuous(limits = nes_limits, expand = expansion(mult = 0.04)) +
                scale_color_viridis_c(
                    name = expression(-log[10](FDR)), limits = fdr_limits,
                    oob = scales::squish
                ) +
                labs(
                    title = title,
                    subtitle = if (is.null(subtitle)) {
                        "Same top 10 pathways and shared NES/FDR scales as the overview"
                    } else subtitle,
                    x = "Normalized enrichment score (NES)", y = NULL,
                    caption = "Positive NES: enriched toward the positive end of the ranked gene list; negative NES: enriched toward the negative end."
                ) +
                theme_bw(base_size = 11) +
                theme(panel.grid.minor = element_blank(), plot.caption = element_text(hjust = 0))
        }

        # Give each facet its own ordered pathway axis while retaining the
        # original pathway names as visible labels.
        overview <- selected_enrichment %>%
            arrange(contrast_id, NES) %>%
            mutate(
                pathway_plot_id = paste(contrast_id, pathway, sep = "___"),
                pathway_label = stringr::str_wrap(pathway_label, width = 34),
                pathway_plot_id = factor(pathway_plot_id, levels = pathway_plot_id)
            )
        pathway_labels <- setNames(overview$pathway_label, as.character(overview$pathway_plot_id))

        overview_plot <- ggplot(overview, aes(NES, pathway_plot_id, color = neg_log10_fdr)) +
            geom_vline(xintercept = 0, color = "grey75", linewidth = 0.4) +
            geom_point(size = 2.5) +
            facet_wrap(~contrast_id, scales = "free_y", ncol = 1) +
            scale_x_continuous(limits = nes_limits, expand = expansion(mult = 0.04)) +
            scale_y_discrete(labels = pathway_labels) +
            scale_color_viridis_c(
                name = expression(-log[10](FDR)), limits = fdr_limits,
                oob = scales::squish
            ) +
            labs(
                title = "Pathway enrichment by contrast",
                subtitle = "Top 10 pathways per contrast; significant pathways are prioritized. NES and FDR scales are shared with the individual plots.",
                x = "Normalized enrichment score (NES)", y = NULL,
                caption = "Positive NES: enrichment toward the positive end of the ranked gene list; negative NES: enrichment toward the negative end."
            ) +
            theme_bw(base_size = 11) +
            theme(
                panel.grid.minor = element_blank(),
                strip.text = element_text(face = "bold", size = 11),
                axis.text.y = element_text(size = 9, lineheight = 0.95),
                plot.caption = element_text(hjust = 0, size = 9),
                plot.margin = margin(t = 12, r = 24, b = 12, l = 28)
            ) +
            coord_cartesian(clip = "off")
        ggsave("results/transcriptomics/figures/pathway_enrichment_overview.png",
               overview_plot, width = 15, height = 16, dpi = 300)

        for (contrast in unique(enrichment$contrast_id)) {
            dat <- filter(selected_enrichment, contrast_id == contrast)
            p <- plot_pathways(dat, paste("Pathway enrichment:", contrast))
            safe_id <- gsub("[^A-Za-z0-9_-]+", "_", contrast)
            ggsave(file.path("results/transcriptomics/figures",
                             paste0("pathway_enrichment_", safe_id, ".png")),
                   p, width = 10, height = 7, dpi = 300)
        }
    }
}

message(
    "Transcriptomics visualization completed"
)
