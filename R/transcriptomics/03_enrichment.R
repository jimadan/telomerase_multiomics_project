suppressPackageStartupMessages({
  library(tidyverse)
  library(fgsea)
  library(msigdbr)
})

source("R/utils.R")

de_results <- readRDS("data/processed/transcriptomics/de_results.rds")
gene_sets_config <- load_config("config/gene_sets.tsv", c("source", "file_or_collection"))

load_config_gene_sets <- function(config) {
  # Config rows can describe different biological tags for the same source
  # collection. Load each collection/file once to avoid duplicate pathways
  # inflating the multiple-testing universe.
  config <- config %>% distinct(source, file_or_collection, .keep_all = TRUE)
  sets <- list()
  for (i in seq_len(nrow(config))) {
    row <- config[i, ]
    if (row$source == "msigdbr") {
      category <- as.character(row$file_or_collection)
      args <- list(species = "Mus musculus")
      if ("collection" %in% names(formals(msigdbr))) {
        args$collection <- category
      } else {
        args$category <- category
      }
      tab <- do.call(msigdbr, args)
      if (!"gene_symbol" %in% names(tab)) stop("msigdbr result has no gene_symbol column")
      if ("gs_name" %in% names(tab)) {
        sets <- c(sets, split(tab$gene_symbol, tab$gs_name))
      }
    } else if (row$source == "custom") {
      gmt <- as.character(row$file_or_collection)
      if (!file.exists(gmt)) stop("Missing gene-set file: ", gmt)
      sets <- c(sets, load_gmt(gmt))
    }
  }
  sets <- sets[lengths(sets) >= 15L]
  if (length(sets) == 0L) stop("No usable gene sets were loaded")
  duplicate_names <- duplicated(names(sets))
  if (any(duplicate_names)) {
    message("Removing ", sum(duplicate_names), " duplicate pathway names")
    sets <- sets[!duplicate_names]
  }
  if (anyDuplicated(names(sets))) stop("Gene-set names must be unique before fgsea")
  message("Loaded ", length(sets), " unique gene sets")
  sets
}

gene_sets <- load_config_gene_sets(gene_sets_config)
dir.create("results/transcriptomics/enrichment", recursive = TRUE, showWarnings = FALSE)
enrichment <- list()

for (id in names(de_results)) {
  de <- de_results[[id]]
  ranks <- de$statistic
  names(ranks) <- de$gene_id
  ranks <- ranks[is.finite(ranks) & !is.na(names(ranks)) & nzchar(names(ranks))]
  ranks <- tapply(ranks, names(ranks), function(x) x[which.max(abs(x))])
  ranks <- sort(unlist(ranks), decreasing = TRUE)
  if (length(ranks) < 15L) stop(id, ": too few ranked genes for enrichment")

  fg <- fgsea(pathways = gene_sets, stats = ranks, minSize = 15, maxSize = 500) %>%
    as_tibble() %>%
    arrange(padj) %>%
    mutate(contrast_id = id)
  enrichment[[id]] <- fg
  write_table(fg, file.path("results/transcriptomics/enrichment", paste0(id, "_fgsea.tsv")))
}

saveRDS(enrichment, "data/processed/transcriptomics/enrichment_results.rds")
write_table(bind_rows(enrichment), "results/transcriptomics/enrichment/all_fgsea.tsv")
message("Enrichment completed using mouse gene sets and mouse gene symbols")
