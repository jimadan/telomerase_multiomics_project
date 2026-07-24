`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

find_project_root <- function() {
  runner_file <- sys.frames()[[1]]$ofile %||% ""

  candidates <- unique(c(
    if (nzchar(runner_file)) {
      dirname(dirname(normalizePath(runner_file, mustWork = FALSE)))
    },
    getwd(),
    file.path(getwd(), "telomerase_multiomics_project")
  ))

  for (candidate in candidates) {
    if (file.exists(file.path(candidate, "R", "00_setup.R")) &&
      file.exists(file.path(candidate, "config", "datasets.tsv"))) {
      return(
        normalizePath(
          candidate,
          winslash = "/",
          mustWork = TRUE
        )
      )
    }
  }

  stop(
    "Could not find project root",
    call. = FALSE
  )
}

setwd(find_project_root())


pipeline_steps <- c(
  "R/01_qc_normalization.R",
  "R/02_differential_expression.R",
  "R/03_enrichment.R",
  "R/04_meta_analysis.R",
  "R/05_telomere_signature.R",
  "R/06_external_signatures.R",
  "R/07_telomere_aging_index.R",
  "R/08_visualization.R"
)


for (step in pipeline_steps) {
  message("\n>>> Running ", step)

  source(step)
}

message("\nPipeline finished.")
