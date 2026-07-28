suppressPackageStartupMessages({
    library(tidyverse)
})
source("R/utils.R")

outdir <- "results/integration"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

safe_read <- function(path) {
    if (!file.exists(path)) stop("Missing file: ", path)
    if (grepl("\\.rds$", path)) {
        return(readRDS(path))
    }
    read_tsv(path, show_col_types = FALSE)
}

tx_file <- "results/transcriptomics/signature/telomere_signature.tsv"
epi_file <- "results/epigenomics/DMR/promoter_enrichment.tsv"
age_file <- "data/processed/epigenomics/epigenetic_age_results.rds"

tx <- safe_read(tx_file)

if (file.exists(epi_file)) {
    epi <- safe_read(epi_file)
} else {
    epi <- tibble()
    message("No epigenomic enrichment file found")
}

if (file.exists(age_file)) {
    age <- safe_read(age_file)
} else {
    age <- tibble()
    message("No epigenetic age file found")
}

if (nrow(epi) > 0) {
    gene_col <- intersect(c("gene_id", "gene", "SYMBOL"), colnames(epi))
    if (length(gene_col) > 0) {
        epi <- epi %>% rename(gene_id = all_of(gene_col[1]))
    }
}

if ("gene_id" %in% colnames(tx) && "gene_id" %in% colnames(epi)) {
    integrated <- inner_join(
        tx,
        epi,
        by = "gene_id"
    )
} else {
    integrated <- tx
    message("Gene overlap unavailable; using transcriptomic signature only")
}

write_table(
    integrated,
    file.path(outdir, "integrated_telomere_signature.tsv")
)

saveRDS(
    integrated,
    file.path(outdir, "integrated_telomere_signature.rds")
)

message("Integration completed")
