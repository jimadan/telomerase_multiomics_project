############################################################
# 00_restructure_project.R
#
# Reorganize telomerase-aging project into multiomics layout
############################################################

rm(list = ls())
options(stringsAsFactors = FALSE)

cat("Starting project restructuring...\n")


############################################################
# Base directories
############################################################

root <- normalizePath(
    ".",
    winslash = "/",
    mustWork = TRUE
)


dirs <- c(

    # CONFIG
    "config",

    # DATA
    "data/gene_sets",

    "data/metadata/transcriptomics",
    "data/metadata/epigenomics",

    "data/raw/transcriptomics",
    "data/raw/epigenomics/methylation",
    "data/raw/epigenomics/atacseq",
    "data/raw/epigenomics/chipseq",

    "data/processed/transcriptomics",
    "data/processed/epigenomics",
    "data/processed/integrated",

    # R
    "R/transcriptomics",
    "R/epigenomics",
    "R/integration",

    # RESULTS
    "results/transcriptomics/qc",
    "results/transcriptomics/differential_expression",
    "results/transcriptomics/enrichment",
    "results/transcriptomics/signature",

    "results/epigenomics/qc",
    "results/epigenomics/DMP",
    "results/epigenomics/DMR",
    "results/epigenomics/epigenetic_age",

    "results/integrated/figures",

    # SCRIPTS
    "scripts"
)


for (d in dirs) {

    path <- file.path(root, d)

    if (!dir.exists(path)) {
        dir.create(
            path,
            recursive = TRUE,
            showWarnings = FALSE
        )

        cat("Created:", d, "\n")
    }
}


############################################################
# Move helper function
############################################################

move_files <- function(files, destination){

    destination <- file.path(root, destination)

    for (f in files){

        source <- file.path(root, f)

        if (file.exists(source)){

            file.rename(
                source,
                file.path(
                    destination,
                    basename(source)
                )
            )

            cat(
                "Moved:",
                f,
                "->",
                destination,
                "\n"
            )

        }
    }
}


############################################################
# Transcriptomics metadata
############################################################

move_files(

    c(
        "data/metadata/transcriptomics/GSE104415_metadata.tsv",
        "data/metadata/transcriptomics/GSE163523_metadata.tsv",
        "data/metadata/transcriptomics/GSE241725_metadata.tsv",
        "data/metadata/transcriptomics/Gao_pseudobulk_metadata.tsv"
    ),

    "data/metadata/transcriptomics"

)



############################################################
# Transcriptomics raw
############################################################

move_files(

    c(
        "data/raw/transcriptomics/GSE104415_expression.tsv",
        "data/raw/transcriptomics/GSE163523_expression.tsv",
        "data/raw/transcriptomics/GSE241725_expression.tsv",
        "data/raw/transcriptomics/Gao_pseudobulk_counts.tsv"
    ),

    "data/raw/transcriptomics"

)


############################################################
# Epigenomics metadata
############################################################

move_files(

    c(
        "data/metadata/epigenomics/methylation/GSE117845_metadata.tsv",
        "data/metadata/epigenomics/methylation/GSE93957_metadata.tsv"
    ),

    "data/metadata/epigenomics"

)


############################################################
# Epigenomics raw methylation
############################################################

move_files(

    c(
        "data/raw/epigenomics/methylation/GSE117845_series_matrix.txt",
        "data/raw/epigenomics/methylation/GSE93957_series_matrix.txt",
        "data/raw/epigenomics/methylation/GSE120132-GPL17021_series_matrix.txt"
    ),

    "data/raw/epigenomics/methylation"

)


############################################################
# Gene sets
############################################################

gene_sets <- list.files(
    "data/gene_sets",
    pattern="\\.gmt$",
    full.names=TRUE
)

cat(
    length(gene_sets),
    "gene sets detected\n"
)



############################################################
# Move R scripts
############################################################

move_files(

    c(
        "R/00_setup.R",
        "R/utils.R"
    ),

    "R"

)


move_files(

    c(
        "R/01_qc_normalization.R",
        "R/02_differential_expression.R",
        "R/03_enrichment.R",
        "R/04_meta_analysis.R",
        "R/05_telomere_signature.R",
        "R/06_external_signatures.R",
        "R/07_telomere_aging_index.R",
        "R/08_visualization.R"
    ),

    "R/transcriptomics"

)



############################################################
# Existing results
############################################################

move_files(

    list.files(
        "results/qc",
        full.names = FALSE
    ),

    "results/transcriptomics/qc"

)


move_files(

    list.files(
        "results/differential_expression",
        full.names = FALSE
    ),

    "results/transcriptomics/differential_expression"

)


move_files(

    list.files(
        "results/enrichment",
        full.names = FALSE
    ),

    "results/transcriptomics/enrichment"

)


move_files(

    list.files(
        "results/signature",
        full.names = FALSE
    ),

    "results/transcriptomics/signature"

)



############################################################
# Create configuration templates
############################################################


if (!file.exists("config/epigenomics.tsv")){

    writeLines(

"dataset_id\tassay_type\texpression_file\tmetadata_file\tspecies\tnotes",

"config/epigenomics.tsv"

    )

}


if (!file.exists("config/transcriptomics.tsv")){

    writeLines(

"dataset_id\tassay_type\texpression_file\tmetadata_file\tspecies\tnotes",

"config/transcriptomics.tsv"

    )

}



############################################################
# Finish
############################################################

cat("\n")
cat("====================================\n")
cat("Project restructuring completed\n")
cat("====================================\n")