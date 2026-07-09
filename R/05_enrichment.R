suppressPackageStartupMessages({
  library(tidyverse)
  library(fgsea)
  library(msigdbr)
})

source("R/00_setup.R")

de_results <- readRDS("data/processed/de_results.rds")

load_project_gene_sets <- function(species = "Homo sapiens") {
  hallmark <- msigdbr(species = species, category = "H") %>%
    split(x = .$gene_symbol, f = .$gs_name)

  custom_files <- gene_sets_config %>%
    filter(source == "custom", file.exists(file_or_collection)) %>%
    pull(file_or_collection)

  custom <- custom_files %>%
    purrr::map(load_gmt) %>%
    purrr::flatten()

  c(hallmark, custom)
}

gene_sets <- load_project_gene_sets()

enrichment_results <- list()

for (contrast_id in names(de_results)) {
  de <- de_results[[contrast_id]]
  ranks <- de %>%
    filter(is.finite(log2FoldChange), is.finite(pvalue)) %>%
    mutate(rank_score = sign(log2FoldChange) * -log10(pmax(pvalue, 1e-300))) %>%
    arrange(desc(rank_score)) %>%
    select(gene_id, rank_score)

  rank_vector <- ranks$rank_score
  names(rank_vector) <- ranks$gene_id
  rank_vector <- sort(rank_vector, decreasing = TRUE)

  fg <- fgsea(pathways = gene_sets, stats = rank_vector, minSize = 5, maxSize = 500) %>%
    as_tibble() %>%
    arrange(padj) %>%
    mutate(contrast_id = contrast_id)

  enrichment_results[[contrast_id]] <- fg
  write_table(fg, file.path("results/enrichment", paste0(contrast_id, "_fgsea.tsv")))
}

all_enrichment <- bind_rows(enrichment_results)
write_table(all_enrichment, "results/enrichment/all_contrasts_fgsea.tsv")
message("Gene set enrichment complete.")

