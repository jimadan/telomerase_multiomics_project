suppressPackageStartupMessages({
    library(tidyverse)
    library(data.table)
    library(ggplot2)
    library(pheatmap)
})

source("R/utils.R")

outdir <- "results/multiomics/figures"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

read_optional <- function(file) {
    if (file.exists(file)) {
        message("Reading ", file)
        return(readRDS(file))
    }
    message("Missing ", file)
    NULL
}

read_table_optional <- function(file) {
    if (file.exists(file)) {
        message("Reading ", file)
        return(data.table::fread(file, data.table = FALSE))
    }
    message("Missing ", file)
    NULL
}

############################
# Transcriptomic signature
############################

tx <- read_optional(
    "data/processed/transcriptomics/telomere_signature.rds"
)

if (!is.null(tx)) {
    if ("gene_id" %in% colnames(tx)) {
        p <- ggplot(
            tx,
            aes(
                reorder(gene_id, mean_effect),
                mean_effect,
                color = class
            )
        ) +
            geom_point(size = 2) +
            coord_flip() +
            theme_bw() +
            labs(
                x = "Gene",
                y = "Effect"
            )

        ggsave(
            paste0(outdir, "/telomere_signature.png"),
            p,
            width = 8,
            height = 6
        )
    }
}

############################
# Differential expression
############################

de <- read_table_optional(
    "results/transcriptomics/differential_expression/all_DE.tsv"
)

if (!is.null(de)) {
    if (all(c("gene_id", "log2FoldChange", "padj") %in% colnames(de))) {
        de$significance <- ifelse(
            de$padj < 0.05,
            "significant",
            "ns"
        )

        p <- ggplot(
            de,
            aes(
                log2FoldChange,
                -log10(padj),
                color = significance
            )
        ) +
            geom_point(alpha = .5) +
            theme_bw() +
            labs(
                x = "log2 fold change",
                y = "-log10 adjusted P"
            )

        ggsave(
            paste0(outdir, "/DE_volcano.png"),
            p,
            width = 7,
            height = 6
        )
    }
}

############################
# Differential methylation
############################

dmp <- read_table_optional(
    "results/epigenomics/DMP/all_DMP.tsv"
)

if (!is.null(dmp)) {
    if ("padj" %in% colnames(dmp)) {
        dmp$significance <- ifelse(
            dmp$padj < 0.05,
            "significant",
            "ns"
        )

        p <- ggplot(
            dmp,
            aes(
                logFC,
                -log10(padj),
                color = significance
            )
        ) +
            geom_point(alpha = .4) +
            theme_bw() +
            labs(
                x = "Methylation effect",
                y = "-log10 adjusted P"
            )

        ggsave(
            paste0(outdir, "/DMP_volcano.png"),
            p,
            width = 7,
            height = 6
        )
    }
}

############################
# Multi-omics overlap
############################

if (!is.null(tx) && !is.null(dmp)) {
    if (
        "gene_id" %in% colnames(tx) &&
            "gene_id" %in% colnames(dmp)
    ) {
        overlap <- intersect(
            unique(tx$gene_id),
            unique(dmp$gene_id)
        )

        write.table(
            data.frame(gene_id = overlap),
            "results/multiomics/multiomics_overlap.tsv",
            sep = "\t",
            row.names = FALSE,
            quote = FALSE
        )

        message(
            "Shared genes: ",
            length(overlap)
        )
    }
}

############################
# Epigenetic age
############################

age <- read_table_optional(
    "results/epigenomics/epigenetic_age.tsv"
)

if (!is.null(age)) {
    num <- names(age)[
        sapply(
            age,
            is.numeric
        )
    ]

    if (length(num) > 0) {
        p <- ggplot(
            age,
            aes(
                seq_along(.data[[num[1]]]),
                .data[[num[1]]]
            )
        ) +
            geom_point(size = 2) +
            theme_bw() +
            labs(
                x = "Sample",
                y = num[1]
            )

        ggsave(
            paste0(outdir, "/epigenetic_age.png"),
            p,
            width = 7,
            height = 5
        )
    }
}

message(
    "Multiomics visualization completed"
)
