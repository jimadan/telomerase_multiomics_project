suppressPackageStartupMessages({
    library(Seurat)
    library(tidyverse)
    library(Matrix)
})

source("R/00_setup.R")

sc_dir <- "data/raw/RNA/Gao_scRNA"

out_expr <- "data/processed/Gao_pseudobulk_counts.tsv"
out_meta <- "data/processed/Gao_pseudobulk_metadata.tsv"

sample_dirs <- list.dirs(
    sc_dir,
    recursive = FALSE
)

pb_list <- list()
meta_list <- list()

for (d in sample_dirs) {
    id <- basename(d)

    message("Processing ", id)

    counts <- Read10X(d)

    obj <- CreateSeuratObject(
        counts = counts,
        project = id,
        min.cells = 3,
        min.features = 200
    )

    obj[["percent.mt"]] <- PercentageFeatureSet(
        obj,
        pattern = "^MT-"
    )

    obj <- subset(
        obj,
        subset =
            nFeature_RNA > 200 &
                nFeature_RNA < 6000 &
                percent.mt < 15
    )

    obj$sample_id <- id

    obj$condition <- ifelse(
        grepl(
            "KO",
            id,
            ignore.case = TRUE
        ),
        "KO",
        "WT"
    )

    # pseudobulk raw counts
    pb <- Matrix::rowSums(
        GetAssayData(
            obj,
            assay = "RNA",
            layer = "counts"
        )
    )

    pb_list[[id]] <- data.frame(
        gene_id = names(pb),
        value = as.numeric(pb),
        check.names = FALSE
    )

    colnames(pb_list[[id]])[2] <- id

    meta_list[[id]] <- tibble(
        sample_id = id,
        condition = obj$condition[1],
        cell_type = "Endothelial"
    )
}


# merge pseudobulk samples

expr <- Reduce(
    function(x, y) {
        full_join(
            x,
            y,
            by = "gene_id"
        )
    },
    pb_list
)

expr[is.na(expr)] <- 0


meta <- bind_rows(meta_list)


write_table(
    expr,
    out_expr
)

write_table(
    meta,
    out_meta
)


message("scRNA pseudobulk completed")
