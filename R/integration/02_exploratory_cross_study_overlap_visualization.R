suppressPackageStartupMessages(library(tidyverse))
source("R/utils.R")

outdir <- "results/integration/figures"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
overlap_file <- "results/integration/exploratory_cross_study_gene_overlap.tsv"
if (!file.exists(overlap_file)) stop("Missing exploratory overlap table: ", overlap_file)
overlap <- read_tsv_safely(overlap_file)

if (nrow(overlap) == 0L) {
  p <- ggplot() + annotate("text", x = 0, y = 0, label = "No candidate genes overlap") +
    xlim(-1, 1) + ylim(-1, 1) + labs(title = "Exploratory cross-study overlap") + theme_void()
} else {
  required <- c("gene_id", "mean_effect", "median_methylation_effect", "contrast_id")
  missing <- setdiff(required, names(overlap))
  if (length(missing)) stop("Overlap table is missing columns: ", paste(missing, collapse = ", "))

  tx <- overlap %>% transmute(gene_id, assay = "Transcriptomic aging-axis summary",
    effect = mean_effect, label = gene_id, value_label = sprintf("%+.2f", mean_effect))
  epi <- overlap %>% transmute(gene_id, assay = "Methylation by tissue",
    effect = median_methylation_effect,
    label = paste0(gene_id, " (", stringr::str_extract(contrast_id, "Cortex|Heart|Liver|Lung"), ")"),
    value_label = sprintf("%+.3f", median_methylation_effect))
  dat <- bind_rows(tx, epi) %>% filter(is.finite(effect)) %>%
    mutate(direction = if_else(effect >= 0, "Positive", "Negative"))

  p <- ggplot(dat, aes(effect, label, color = direction)) +
    geom_vline(xintercept = 0, color = "grey65") +
    geom_segment(aes(x = 0, xend = effect, yend = label), linewidth = .7) +
    geom_point(size = 2.8) +
    geom_text(aes(label = value_label), nudge_y = .23, size = 3, show.legend = FALSE) +
    facet_wrap(vars(assay), scales = "free", ncol = 1) +
    scale_color_manual(values = c(Positive = "#B44B4B", Negative = "#3B78A5")) +
    labs(title = "Candidate genes in both omics analyses",
      subtitle = "Separate cohorts; descriptive overlap, not a confirmatory shared signature",
      x = "Effect (units differ by panel)", y = NULL, color = "Effect sign",
      caption = "RNA: mean aging-axis log2 fold change. Methylation: promoter beta difference (41 weeks minus 1 week), by tissue. No formal overlap test or independent validation.") +
    theme_bw() + theme(legend.position = "top", panel.grid.minor = element_blank(),
      plot.caption = element_text(hjust = 0), plot.caption.position = "plot")
}

ggsave(file.path(outdir, "exploratory_cross_study_gene_overlap.png"), p, width = 9, height = 7, dpi = 300)
