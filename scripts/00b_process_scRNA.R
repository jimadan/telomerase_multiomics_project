# ============================================================
# GSE172410: MOUSE AGING scRNA-seq
# QC AND PSEUDOBULK COUNT GENERATION
# Young (6 months): n = 3 | Old (24 months): n = 3
# Species: Mus musculus | Tissue: Skeletal muscle
# 1. Load 10X counts 2. QC 3. Filter 4. Remove doublets
# 5. Retain mononuclear cells 6. Aggregate raw counts
# 7. Export pseudobulk counts and metadata
# NO normalization, clustering, PCA or DE
# ============================================================

# 0. PACKAGES
suppressPackageStartupMessages({
    library(Seurat)
    library(tidyverse)
    library(Matrix)
    library(SingleCellExperiment)
    library(scDblFinder)
})
source("R/00_setup.R")
set.seed(1234)

# 1. CONFIGURATION
dataset_id <- "GSE172410_Aging_Muscle"
sc_dir <- "data/raw/transcriptomics/scRNA/GSE172410"
out_dir <- file.path("data/processed/transcriptomics", dataset_id)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

out_expr <- file.path(out_dir, "pseudobulk_counts.tsv")
out_meta <- file.path(out_dir, "pseudobulk_metadata.tsv")
out_qc <- file.path(out_dir, "QC_summary.tsv")

# QC thresholds
min_features <- 200
max_features <- 6000
min_counts <- 500
max_mito <- 15
run_doublet_detection <- TRUE

# Cell selection: retain all QC-passing singlets
cell_selection <- "all"
celltype_column <- "cell_type"
celltype_label <- NULL

# 2. SAMPLE METADATA
sample_info <- tibble(
    sample_id = c(
        "GSM5255166", "GSM5255167", "GSM5255168",
        "GSM5255169", "GSM5255170", "GSM5255171"
    ),
    original_sample = c(
        "Young Muscle rep1", "Young Muscle rep2",
        "Young Muscle rep3", "Old Muscle rep1",
        "Old Muscle rep2", "Old Muscle rep3"
    ),
    condition = c("Young", "Young", "Young", "Old", "Old", "Old"),
    age_months = c(6, 6, 6, 24, 24, 24),
    tissue = "Skeletal_muscle",
    species = "Mus_musculus",
    dataset_id = dataset_id
)

# 3. VALIDATE SAMPLE METADATA
stopifnot(!anyDuplicated(sample_info$sample_id))
stopifnot(all(sample_info$condition %in% c("Young", "Old")))

if (sum(sample_info$condition == "Young") != 3 ||
    sum(sample_info$condition == "Old") != 3) {
    stop("Expected 3 Young and 3 Old biological samples.")
}

# 4. FIND SAMPLE DIRECTORIES
sample_dirs <- list.dirs(sc_dir, recursive = TRUE, full.names = TRUE)
sample_dirs <- sample_dirs[
    file.exists(file.path(sample_dirs, "matrix.mtx")) |
        file.exists(file.path(sample_dirs, "matrix.mtx.gz"))
]

if (length(sample_dirs) == 0) {
    stop("No 10X matrix directories found. Check extracted GEO files.")
}

dir_info <- tibble(
    sample_dir = sample_dirs,
    sample_id = stringr::str_extract(basename(sample_dirs), "GSM[0-9]+")
) %>% filter(!is.na(sample_id))

if (anyDuplicated(dir_info$sample_id)) {
    stop("Multiple directories found for the same GSM accession.")
}

missing_samples <- setdiff(sample_info$sample_id, dir_info$sample_id)
if (length(missing_samples) > 0) {
    stop("Missing GEO samples: ", paste(missing_samples, collapse = ", "))
}

dir_info <- sample_info %>%
    select(sample_id) %>%
    left_join(dir_info, by = "sample_id")

if (any(is.na(dir_info$sample_dir))) {
    stop("Could not match all sample directories.")
}

# 5. PROCESS INDIVIDUAL SAMPLES
pb_list <- list()
meta_list <- list()
qc_list <- list()

for (i in seq_len(nrow(dir_info))) {
    d <- dir_info$sample_dir[i]
    id <- dir_info$sample_id[i]
    info <- sample_info %>% filter(sample_id == id)
    condition <- info$condition[[1]]
    age <- info$age_months[[1]]

    message("\n====================================")
    message("Processing: ", id)
    message("Condition: ", condition, " | Age: ", age, " months")
    message("====================================")

    # 5.1 Read raw 10X counts
    counts <- Read10X(d)
    if (is.list(counts)) {
        if (!"Gene Expression" %in% names(counts)) {
            stop("Gene Expression matrix missing: ", id)
        }
        counts <- counts[["Gene Expression"]]
    }
    if (nrow(counts) == 0 || ncol(counts) == 0) {
        stop("Empty count matrix: ", id)
    }

    # 5.2 Create Seurat object
    obj <- CreateSeuratObject(
        counts = counts, project = id,
        min.cells = 0, min.features = 0
    )

    # 5.3 Calculate QC metrics
    obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^(MT-|mt-)")
    obj[["percent.ribo"]] <- PercentageFeatureSet(obj, pattern = "^(RPL|RPS|Rpl|Rps)")
    obj[["percent.HB"]] <- PercentageFeatureSet(obj, pattern = "^(HB[ABDEGMQZ]|Hba|Hbb)")
    cells_before <- ncol(obj)

    # 5.4 Filter low-quality cells
    obj <- subset(
        obj,
        subset = nFeature_RNA > min_features &
            nFeature_RNA < max_features &
            nCount_RNA > min_counts &
            percent.mt < max_mito
    )
    cells_after_qc <- ncol(obj)

    if (cells_after_qc == 0) {
        warning("No cells remaining after QC: ", id)
        next
    }

    # 5.5 Add sample metadata
    obj$sample_id <- id
    obj$condition <- condition
    obj$age_months <- age
    obj$tissue <- "Skeletal_muscle"
    obj$dataset_id <- dataset_id

    # 5.6 Doublet detection
    if (run_doublet_detection) {
        sce <- as.SingleCellExperiment(obj)
        sce <- scDblFinder(sce)
        obj$doublet_class <- colData(sce)$scDblFinder.class
        obj$doublet_score <- colData(sce)$scDblFinder.score
        obj <- subset(obj, subset = doublet_class == "singlet")
    }
    cells_after_doublets <- ncol(obj)

    if (cells_after_doublets == 0) {
        warning("No singlets remaining: ", id)
        next
    }

    # 5.7 Cell selection
    if (cell_selection == "annotated") {
        if (!celltype_column %in% colnames(obj@meta.data)) {
            stop("Missing cell annotation column: ", celltype_column)
        }
        if (is.null(celltype_label)) {
            stop("Specify celltype_label.")
        }
        obj <- subset(
            obj,
            cells = colnames(obj)[
                obj@meta.data[[celltype_column]] == celltype_label
            ]
        )
        selected_celltype <- celltype_label
    } else {
        selected_celltype <- "Mononuclear_mixed"
    }

    cells_final <- ncol(obj)
    if (cells_final == 0) {
        warning("No cells remaining after selection: ", id)
        next
    }
    obj$cell_type <- selected_celltype

    # 5.8 QC summary
    qc_list[[id]] <- tibble(
        sample_id = id,
        condition = condition,
        age_months = age,
        cells_before = cells_before,
        cells_after_qc = cells_after_qc,
        cells_after_doublets = cells_after_doublets,
        cells_final = cells_final,
        cells_removed_qc = cells_before - cells_after_qc,
        cells_removed_doublets = cells_after_qc - cells_after_doublets,
        median_features = median(obj$nFeature_RNA),
        median_counts = median(obj$nCount_RNA),
        median_mito = median(obj$percent.mt),
        median_ribo = median(obj$percent.ribo),
        median_HB = median(obj$percent.HB)
    )

    # 5.9 Aggregate raw counts per sample
    raw_counts <- GetAssayData(obj, assay = "RNA", layer = "counts")
    pb <- Matrix::rowSums(raw_counts)

    pb_list[[id]] <- data.frame(
        gene_id = rownames(raw_counts),
        value = as.numeric(pb),
        check.names = FALSE
    )
    colnames(pb_list[[id]])[2] <- id

    # 5.10 Sample metadata
    meta_list[[id]] <- tibble(
        sample_id = id,
        original_sample = info$original_sample,
        dataset_id = dataset_id,
        species = "Mus_musculus",
        tissue = "Skeletal_muscle",
        condition = condition,
        age_months = age,
        cell_type = selected_celltype,
        n_cells = cells_final
    )

    message(
        "Completed: ", id,
        " | QC cells: ", cells_after_qc,
        " | singlets: ", cells_after_doublets,
        " | final cells: ", cells_final
    )
}

# 6. VALIDATE PROCESSED SAMPLES
if (length(pb_list) == 0) stop("No samples passed processing.")
if (length(pb_list) != length(meta_list)) {
    stop("Pseudobulk counts and metadata are inconsistent.")
}
if (length(pb_list) != 6) {
    stop("Expected 6 samples, but only ", length(pb_list), " passed processing.")
}

# 7. MERGE PSEUDOBULK COUNTS
expr <- Reduce(
    function(x, y) full_join(x, y, by = "gene_id"),
    pb_list
)
expr[is.na(expr)] <- 0
expr <- expr %>% select(gene_id, all_of(names(pb_list)))
expr <- expr %>% mutate(
    across(-gene_id, ~ as.integer(round(.x)))
)

# 8. MERGE SAMPLE METADATA
meta <- bind_rows(meta_list)
stopifnot(identical(names(expr)[-1], meta$sample_id))

# 9. QC SUMMARY
qc_summary <- bind_rows(qc_list)

# 10. EXPORT FILES
write_table(expr, out_expr)
write_table(meta, out_meta)
write_table(qc_summary, out_qc)

# 11. FINAL VALIDATION
message("\n====================================")
message("GSE172410 PSEUDOBULK COMPLETED")
message("====================================")
message("Dataset: ", dataset_id)
message("Species: Mus musculus")
message("Tissue: Skeletal muscle")
message("Young samples: ", sum(meta$condition == "Young"))
message("Old samples: ", sum(meta$condition == "Old"))
message("Genes: ", nrow(expr))
message("Total cells: ", sum(meta$n_cells))
message("Counts: ", out_expr)
message("Metadata: ", out_meta)
message("QC summary: ", out_qc)
message("====================================")
