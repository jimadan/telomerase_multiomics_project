suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(matrixStats)
})
source("R/utils.R")

beta_file <- "data/raw/epigenomics/methylation/GSE93957_RAW/GSE93957_beta_matrix.tsv.gz"
if (!file.exists(beta_file)) stop("Missing beta matrix: ", beta_file)

beta_df <- fread(beta_file, data.table = FALSE)
if (!"CpG" %in% names(beta_df)) stop("Expected CpG identifier column in beta matrix")
rownames(beta_df) <- beta_df$CpG
beta_df$CpG <- NULL
beta <- as.matrix(beta_df)
storage.mode(beta) <- "numeric"

# No validated clock coefficients are currently configured. This is a
# descriptive mean-methylation proxy across the most variable CpGs only.
vars <- matrixStats::rowVars(beta, na.rm = TRUE)
valid <- which(is.finite(vars) & vars > 0)
if (length(valid) == 0L) stop("No variable CpGs available for proxy score")
top_cpg <- valid[order(vars[valid], decreasing = TRUE)]
top_cpg <- head(top_cpg, min(500L, length(top_cpg)))
score <- colMeans(beta[top_cpg, , drop = FALSE], na.rm = TRUE)

samples <- read_tsv_safely("config/epigenomics_samples.tsv")
metadata <- samples %>% filter(sample_id %in% names(score))
metadata <- metadata[match(names(score), metadata$sample_id), , drop = FALSE]
result <- tibble(
  sample_id = names(score),
  mean_variable_CpG_methylation_proxy = unname(score),
  score_type = "exploratory mean beta value across top 500 variable CpGs"
) %>%
  left_join(metadata, by = "sample_id")

write_table(result, "results/epigenomics/age/GSE93957_epigenetic_age.tsv")
dir.create("data/processed/epigenomics", recursive = TRUE, showWarnings = FALSE)
saveRDS(result, "data/processed/epigenomics/epigenetic_age_results.rds")
message("Exploratory methylation proxy completed; this is not a calibrated epigenetic age")
