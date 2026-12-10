suppressPackageStartupMessages({
  library(tidyverse)
  library(GenomicRanges)
  library(GenomicFeatures)
  library(AnnotationDbi)
  library(TxDb.Mmusculus.UCSC.mm10.knownGene)
  library(org.Mm.eg.db)
})
source("R/utils.R")

dmp_file <- "data/processed/epigenomics/dmp_results.rds"
annotation_file <- "data/gene_sets/mm10_cpg_annotation.tsv"
outdir <- "results/epigenomics/DMR"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
if (!file.exists(dmp_file)) stop("Missing DMP results: ", dmp_file)

dmp <- readRDS(dmp_file) %>% bind_rows()
if ("padj" %in% names(dmp)) {
  dmp <- dmp %>% filter(!is.na(padj), padj < 0.05)
} else if ("adj.P.Val" %in% names(dmp)) {
  dmp <- dmp %>% filter(!is.na(adj.P.Val), adj.P.Val < 0.05)
} else {
  stop("DMP results have no adjusted p-value column")
}
if (!"probe_id" %in% names(dmp)) stop("DMP results have no probe_id")

if (nrow(dmp) == 0L) {
  empty <- tibble(
    probe_id = character(),
    gene_id = character(),
    region = character(),
    annotation_source = character()
  )
  write_table(empty, file.path(outdir, "annotated_DMP_gene_mapping.tsv"))
  write_table(empty, file.path(outdir, "promoter_DMP_gene_mapping.tsv"))
  message("No CpGs passed FDR < 0.05; wrote empty annotation tables")
} else {
anno <- NULL
if (file.exists(annotation_file)) {
  candidate <- read_tsv(annotation_file, show_col_types = FALSE) %>%
    rename_with(make.names)
  gene_col <- intersect(c("gene_id", "gene", "Gene", "SYMBOL", "symbol", "entrez_id", "ENTREZID"), names(candidate))
  probe_col <- intersect(c("probe_id", "CpG", "cpg", "Probe_ID", "ID"), names(candidate))
  if (length(gene_col) && length(probe_col)) {
    anno <- candidate %>%
      transmute(probe_id = as.character(.data[[probe_col[1]]]),
                gene_id = as.character(.data[[gene_col[1]]]),
                region = if ("region" %in% names(candidate)) as.character(region) else "unclassified",
                annotation_source = "provided_annotation") %>%
      filter(!is.na(gene_id), nzchar(gene_id))
  }
}

# The bundled table is a placeholder. If it does not map current CpG IDs,
# derive promoter and gene-body overlaps from the documented mm10 reference.
if (is.null(anno) || nrow(anno) < 100L || !any(dmp$probe_id %in% anno$probe_id)) {
  coords <- stringr::str_match(as.character(dmp$probe_id), "^(?:chr)?([^:]+):([0-9]+)$")
  valid <- !is.na(coords[, 1])
  if (!any(valid)) stop("CpG IDs are not parseable as chromosome:position")
  chromosome <- coords[valid, 2]
  chromosome <- ifelse(chromosome %in% c("M", "MT"), "chrM", paste0("chr", sub("^chr", "", chromosome)))
  cpg_gr <- GRanges(seqnames = chromosome, ranges = IRanges(start = as.integer(coords[valid, 3]), width = 1L))
  cpg_ids <- as.character(dmp$probe_id[valid])

  txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene::TxDb.Mmusculus.UCSC.mm10.knownGene
  genes <- GenomicFeatures::genes(txdb)
  entrez <- names(genes)
  symbols <- AnnotationDbi::mapIds(
    org.Mm.eg.db::org.Mm.eg.db,
    keys = entrez,
    keytype = "ENTREZID",
    column = "SYMBOL",
    multiVals = "first"
  )
  gene_symbols <- ifelse(is.na(symbols) | !nzchar(symbols), entrez, unname(symbols))

  promoters <- trim(GenomicFeatures::promoters(genes, upstream = 2000L, downstream = 500L))
  promoter_hits <- findOverlaps(cpg_gr, promoters, ignore.strand = TRUE)
  promoter_anno <- tibble(
    probe_id = cpg_ids[queryHits(promoter_hits)],
    gene_id = gene_symbols[subjectHits(promoter_hits)],
    region = "promoter",
    annotation_source = "TxDb.Mmusculus.UCSC.mm10.knownGene; TSS -2kb/+0.5kb"
  )

  remaining <- setdiff(cpg_ids, promoter_anno$probe_id)
  gene_body_hits <- findOverlaps(cpg_gr[cpg_ids %in% remaining], genes, ignore.strand = TRUE)
  gene_body_anno <- tibble(
    probe_id = cpg_ids[cpg_ids %in% remaining][queryHits(gene_body_hits)],
    gene_id = gene_symbols[subjectHits(gene_body_hits)],
    region = "gene_body",
    annotation_source = "TxDb.Mmusculus.UCSC.mm10.knownGene"
  )
  anno <- bind_rows(promoter_anno, gene_body_anno) %>% distinct()
}

annotated <- dmp %>%
  mutate(probe_id = as.character(probe_id)) %>%
  inner_join(anno, by = "probe_id")
promoter_dmp <- annotated %>% filter(region %in% c("promoter", "TSS200", "TSS1500"))

write_table(annotated, file.path(outdir, "annotated_DMP_gene_mapping.tsv"))
write_table(promoter_dmp, file.path(outdir, "promoter_DMP_gene_mapping.tsv"))
message("Significant CpGs annotated; promoter overlaps are mappings, not enrichment statistics")
}
