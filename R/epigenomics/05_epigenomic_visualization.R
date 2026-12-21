suppressPackageStartupMessages(library(tidyverse))
source("R/utils.R")

outdir <- "results/epigenomics/figures"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

qc_file <- "results/epigenomics/qc/GSE93957_QC.tsv"
if (file.exists(qc_file)) {
  qc <- read_tsv_safely(qc_file)
  qc_score <- "mean_variable_CpG_methylation_proxy"
  if (all(c("organ", qc_score) %in% names(qc))) {
    p <- ggplot(qc, aes(x = organ, y = .data[[qc_score]], color = condition)) +
      geom_point(position = position_jitter(width = 0.12), size = 2) +
      labs(
        title = "Exploratory methylation proxy by tissue",
        subtitle = "Mean beta value across the 500 most variable CpGs; same score as epigenetic_age.png",
        x = "Tissue", y = "Mean beta value", color = "Age group"
      ) +
      theme_bw() + theme(axis.text.x = element_text(angle = 35, hjust = 1))
    ggsave(file.path(outdir, "QC_mean_methylation.png"), p, width = 8, height = 5, dpi = 300)
  }
}

dmp_file <- "results/epigenomics/DMP/all_DMP.tsv"
if (file.exists(dmp_file)) {
  dmp <- read_tsv_safely(dmp_file)
  if (all(c("beta_difference", "padj", "contrast_id") %in% names(dmp))) {
    dmp <- dmp %>% mutate(
      significance = !is.na(padj) & padj < 0.05,
      neg_log10_padj = -log10(pmax(padj, .Machine$double.xmin))
    )
    p <- ggplot(dmp, aes(beta_difference, neg_log10_padj, color = significance)) +
      geom_point(alpha = 0.4, size = 0.8) +
      facet_wrap(~contrast_id, scales = "free") +
      scale_color_manual(values = c(`FALSE` = "grey65", `TRUE` = "firebrick")) +
      labs(x = "Change in beta value (test minus reference)", y = "-log10 adjusted p-value", color = "FDR < 0.05") +
      theme_bw()
    ggsave(file.path(outdir, "DMP_volcano.png"), p, width = 11, height = 8, dpi = 300)
  }
}

age_file <- "results/epigenomics/age/GSE93957_epigenetic_age.tsv"
if (file.exists(age_file)) {
  age <- read_tsv_safely(age_file)
  score_col <- "mean_variable_CpG_methylation_proxy"
  if (all(c(score_col, "age", "organ") %in% names(age))) {
    p <- ggplot(age, aes(x = age, y = .data[[score_col]], color = age)) +
      geom_point(size = 2.5, position = position_jitter(width = 0.08)) +
      facet_wrap(~organ, scales = "free_x") +
      labs(
        title = "Exploratory methylation proxy",
        subtitle = "Mean beta value across the 500 most variable CpGs; not a calibrated age estimate",
        x = "Age group",
        y = "Mean beta value"
      ) +
      theme_bw() + theme(legend.position = "none")
    ggsave(file.path(outdir, "epigenetic_age.png"), p, width = 10, height = 6, dpi = 300)
  }
}

message("Epigenomic visualization completed")
