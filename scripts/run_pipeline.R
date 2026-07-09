`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

find_project_root <- function() {
  runner_file <- sys.frames()[[1]]$ofile %||% ""
  candidates <- unique(c(
    if (nzchar(runner_file)) dirname(dirname(normalizePath(runner_file, mustWork = FALSE))),
    getwd(),
    file.path(getwd(), "telomerase_multiomics_project")
  ))

  for (candidate in candidates) {
    if (file.exists(file.path(candidate, "R", "00_setup.R")) &&
        file.exists(file.path(candidate, "config", "datasets.tsv"))) {
      return(normalizePath(candidate, winslash = "/", mustWork = TRUE))
    }
  }

  stop("Could not find the telomerase_multiomics_project root from: ", getwd(), call. = FALSE)
}

setwd(find_project_root())

pipeline_steps <- c(
  "R/01_qc_normalization.R",
  "R/02_differential_expression.R",
  "R/03_batch_integration.R",
  "R/04_meta_analysis.R",
  "R/05_enrichment.R",
  "R/06_telomere_aging_index.R"
)

for (step in pipeline_steps) {
  message("\n>>> Running ", step)
  source(step)
}

message("\nPipeline finished.")
