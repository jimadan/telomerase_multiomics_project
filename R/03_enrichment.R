suppressPackageStartupMessages({
  library(tidyverse)
  library(fgsea)
  library(msigdbr)
})
source("R/00_setup.R")

de_results <- readRDS("data/processed/de_results.rds")

load_config_gene_sets <- function(config){
  sets <- list()
  for(i in seq_len(nrow(config))){
    gs <- config[i,]
    message("Loading: ", gs$gene_set_id)
    if(gs$source == "msigdbr"){
      x <- msigdbr(
        species="Homo sapiens",
        category=gs$file_or_collection
      ) %>%
        split(.$gene_symbol, .$gs_name)
      sets <- c(sets,x)
    }
    if(gs$source == "custom"){
      x <- load_gmt(gs$file_or_collection)
      sets <- c(sets,x)
    }
  }
  sets
}

gene_sets <- load_config_gene_sets(gene_sets_config)

enrichment <- list()

for(id in names(de_results)){
  de <- de_results[[id]]
  ranks <- de$statistic
  names(ranks) <- de$gene_id
  ranks <- ranks[is.finite(ranks)]
  ranks <- sort(
    ranks + runif(length(ranks),-1e-10,1e-10),
    decreasing=TRUE
  )

  fg <- fgsea(
    pathways=gene_sets,
    stats=ranks,
    minSize=15,
    maxSize=500
  ) %>%
    as_tibble() %>%
    arrange(padj) %>%
    mutate(contrast_id=id)

  enrichment[[id]] <- fg

  write_table(
    fg,
    paste0("results/enrichment/",id,"_fgsea.tsv")
  )
}

saveRDS(
  enrichment,
  "data/processed/enrichment_results.rds"
)

write_table(
  bind_rows(enrichment),
  "results/enrichment/all_fgsea.tsv"
)

message("Enrichment completed")